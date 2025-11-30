# Installation et chargement des packages 

library(dplyr)
library(tibble)
library(purrr)
library(ggplot2)
library(momentuHMM)
library(fitdistrplus)
library(circular)
library(CircStats)
library(stringr)

# Chargement des données 

df <- read.table(file.choose(), 
                 header = TRUE, 
                 sep = ",", 
                 stringsAsFactors = FALSE)

# Fonction de conversion des angles entre –π et π

convert_to_minus_pi_pi <- function(theta) {
  ((theta + pi) %% (2 * pi)) - pi
}

# Calcul des steps et angles
compute_step_angle <- function(data) {
  data %>%
    arrange(t) %>%
    mutate(
      dx = x - lag(x),
      dy = y - lag(y),
      dt = t - lag(t),
      direction = atan2(dy, dx),
      step = sqrt(dx^2 + dy^2) / dt,
      angle = direction - lag(direction),
      angle = convert_to_minus_pi_pi(angle)
    )
}

# Préparation des données
df <- df %>%
  mutate(ID = id) %>%
  dplyr::select(ID, x, y, t) %>%
  group_by(ID) %>%
  compute_step_angle()

# Nettoyage des données manquantes

df <- df %>% na.omit()

# Verification
sum(is.na(df))

# Sélection de la base de données pour les HMM 

## Liste ordonnée du nombre d'observation par parcours

nb_par_parcours <- sort(table(df$ID), 
                        decreasing = TRUE)
nb_par_parcours

## Choisir les 10 parcours les plus longs

top10_parcours <- head(nb_par_parcours, 10) 

## Récupérer l'identifiant des 10 parcours les plus longs

top10_ids <- names(top10_parcours) 

## Top 10 des parcours les plus long

df_HMM_top10 <- df[df$ID %in% top10_ids,]

# Forcer la classe "momenthuHMMData" à df_HMM

class(df_HMM_top10) <- c("momentuHMMData", "data.frame")

# Changer le type de la variable circulaire

df_HMM_top10$angle <- circular(df_HMM_top10$angle, units = "radians", modulo = "asis")


#####################################################################

# On garde une fourmi pour l'instant
id <- which.max(table(df$ID))


# Filtrer selon un id
df_HMM <- filter(df, 
                 ID == id)

# Forcer la classe "momenthuHMMData" à df_HMM

class(df_HMM) <- c("momentuHMMData", 
                   "data.frame")



# Dimension de la base

dim(df_HMM)

# Changer le type de la variable circulaire

df_HMM$angle <- circular(df_HMM$angle, 
                         units = "radians", 
                         modulo = "asis")

# Résumé de la base de données

summary(df_HMM)



# Choix des paramètres initiaux et ajustement des modèles 

## Fonction à utiliser

HMM_SRLR <- function(
    data,
    nbStates = 2,
    dist = list(step = "gamma", angle = "vm"),
    n_short = 50,
    maxiter_short = 20,
    maxiter_long = 1000,
    eps_diag = 1e-3,
    jitter_sd = 0.4,
    nll_tol = 2,
    seed = NULL,
    ...
) {
  if (!is.null(seed)) set.seed(seed)
  
  # ── 1. Moments globaux pour l'initialisation ─────────────────────────
  ## 1a. Pas (step) ~ Gamma
  gamma_fit <- MASS::fitdistr(data$step, densfun = "gamma")$estimate
  shape_hat <- gamma_fit["shape"]
  scale_hat <- 1 / gamma_fit["rate"]
  
  ## 1b. Angle ~ von Mises
  vm_fit <- circular::mle.vonmises(circular::circular(data$angle))
  kappa_hat <- as.numeric(vm_fit$kappa)
  
  # Séquence de facteurs
  scalers <- seq(0.5, 1.5, length.out = nbStates)
  
  basePar <- list(
    step = c(shape_hat * scalers, scale_hat * scalers),
    angle = kappa_hat * scalers
  )
  
  # ── Générateur de paramètres avec jitter log-normal
  ld_jitter <- function(x) x * rlnorm(length(x), meanlog = -0.5 * jitter_sd^2, sdlog = jitter_sd)
  gen_Par0 <- function() list(step = ld_jitter(basePar$step), angle = ld_jitter(basePar$angle))
  
  # ── 2. Short-runs
  progressr::handlers(global = TRUE)
  short_tbl <- progressr::with_progress({
    p <- progressr::progressor(steps = n_short)
    purrr::map_dfr(seq_len(n_short), function(i) {
      Par0_i <- gen_Par0()
      fit_i <- try(
        momentuHMM::fitHMM(
          data = data,
          nbStates = nbStates,
          dist = dist,
          Par0 = Par0_i,
          control = list(maxit = maxiter_short),
          angleMean = FALSE,
          ...
        ),
        silent = TRUE
      )
      
      p(message = paste("run", i))
      
      if (inherits(fit_i, "try-error")) return(dplyr::tibble(run = i, valid = FALSE, nll = Inf, fit = list(NULL)))
      
      diag_ok <- all(diag(fit_i$mle$gamma) > eps_diag & diag(fit_i$mle$gamma) < 1 - eps_diag)
      
      dplyr::tibble(
        run = i,
        valid = diag_ok,
        nll = if (diag_ok) fit_i$mod$minimum else Inf,
        fit = list(fit_i)
      )
    })
  })
  
  if (!any(short_tbl$valid)) stop("Aucun short-run valide ; ajustez eps_diag ou jitter_sd.")
  
  best_nll <- min(short_tbl$nll[short_tbl$valid])
  short_tbl <- short_tbl %>%
    dplyr::mutate(valid = valid & nll <= best_nll + nll_tol)
  
  if (!any(short_tbl$valid)) stop("Tous les runs valides dépassent nll_tol ; augmentez nll_tol.")
  
  best_short <- short_tbl %>% dplyr::filter(valid) %>% dplyr::slice_min(nll, n = 1)
  message("✔ Short-run terminé. Run #", best_short$run, " retenu (–logLik = ", round(best_short$nll, 2), ").")
  
  # ── 3. Long-run
  best_step_means <- best_short$fit[[1]]$mle$step["mean", ]
  best_step_sds   <- best_short$fit[[1]]$mle$step["sd", ]
  best_kappas     <- best_short$fit[[1]]$mle$angle["concentration", ]
  
  best_Par0 <- list(
    step = c(best_step_means, best_step_sds),
    angle = best_kappas
  )
  
  long_fit <- momentuHMM::fitHMM(
    data = data,
    nbStates = nbStates,
    dist = dist,
    Par0 = best_Par0,
    control = list(maxit = maxiter_long),
    angleMean = FALSE,
    CI = TRUE,  # calcul des IC et SE
    ...
  )
  
  list(
    short_runs = short_tbl,
    best_short = best_short$fit[[1]],
    long_run = long_fit
  )
}



###################### Avec la variable step sans transformation

### 2 états

mod_1 <- HMM_SRLR(df_HMM, seed = 123)

### 3 états

mod_2 <- HMM_SRLR(df_HMM, nbStates = 3, seed = 123)
summary(mod_2$long_run)
#### Calcul des BIC
# nombre d'observations
n <- nrow(df_HMM)

# -log-likelihood (de la sortie de fitHMM)
nll_2 <- mod_1$long_run$mod$minimum  # ici : 17901

# nombre de paramètres (longueur du vecteur de paramètres estimés)
k_2 <- length(mod_1$long_run$mod$estimate)  

# BIC
BIC_2 <- 2 * nll_2 + k_2 * log(n)
BIC_2

nll_3 <- mod_2$long_run$mod$minimum
k_3   <- length(mod_2$long_run$mod$estimate)
BIC_3 <- 2 * nll_3 + k_3 * log(n)
BIC_3

data.frame(
  Model = c("2 états", "3 états"),
  nll = c(nll_2, nll_3),
  k = c(k_2, k_3),
  BIC = c(BIC_2, BIC_3)
)


##################### En utilisant la transformation puissance 2 sur step

df_HMM_1 <- df_HMM
df_HMM_1$step <- (df_HMM_1$step)^2

### 2 états

mod_3 <- HMM_SRLR(df_HMM_1, seed = 123)

### 3 états

mod_4 <- HMM_SRLR(df_HMM_1, nbStates = 3, seed = 123)

##################### En utilisant la transformation (1 + step)^1.5 - 1 sur step 

df_HMM_2 <- df_HMM
df_HMM_2$step <- (1 + df_HMM_2$step)^1.5 - 1


### 2 états

mod_5 <- HMM_SRLR(df_HMM_2, seed = 123)

### 3 états

mod_6 <- HMM_SRLR(df_HMM_2, nbStates = 3, seed = 123)

##################### En utilisant la transformation (1 + step)^2 - 1 sur step

df_HMM_3 <- df_HMM
df_HMM_3$step <- (1 + df_HMM_3$step)^2 - 1


### 2 états

mod_7 <- HMM_SRLR(df_HMM_3, seed = 123)

### 3 états

mod_8 <- HMM_SRLR(df_HMM_3, nbStates = 3, seed = 123)


#####################################################################################################################
################# Vérification de l'adéquation des modèles ##########################################################
#####################################################################################################################

###################### Avec la variable step sans transformation

### 2 états

### Ouvrir un fichier PNG
png("Anal_pseudo_resid_step_2_états.png", width = 800, height = 600)
plotPR(mod_1$long_run)
dev.off()


### 3 états

### Ouvrir un fichier PNG
png("Anal_pseudo_resid_step_3_états.png", width = 800, height = 600)
plotPR(mod_2$long_run)
dev.off()

###################### En utilisant la transformation puissance 2 sur step

### 2 états

### Ouvrir un fichier PNG
png("Anal_pseudo_resid_step2_2_états.png", width = 800, height = 600)
plotPR(mod_3$long_run)
dev.off()

### 3 états

### Ouvrir un fichier PNG
png("Anal_pseudo_resid_step2_3_états.png", width = 800, height = 600)
plotPR(mod_4$long_run)
dev.off()

###################### En utilisant la transformation (1 + step)^1.5 - 1 sur step 

### 2 états

### Ouvrir un fichier PNG
png("Anal_pseudo_resid_trans_step_n1.5_2_états.png", width = 800, height = 600)
plotPR(mod_5$long_run)
dev.off()

### 3 états

### Ouvrir un fichier PNG
png("Anal_pseudo_resid_trans_step_n1.5_3_états.png", width = 800, height = 600)
plotPR(mod_6$long_run)
dev.off()

###################### En utilisant la transformation (1 + step)^2 - 1 sur step

### 2 états

### Ouvrir un fichier PNG
png("Anal_pseudo_resid_trans_step_n2_2_états.png", width = 800, height = 600)
plotPR(mod_7$long_run)
dev.off()

### 3 états

### Ouvrir un fichier PNG
png("Anal_pseudo_resid_trans_step_n2_3_états.png", width = 800, height = 600)
plotPR(mod_8$long_run)
dev.off()


# Interprétation

## Paramètres estimés (la bonne formule à utiliser)

library(dplyr)
library(tidyr)
library(purrr)
library(tibble)

ci_real <- mod_8$long_run$CIreal

# Fonction de transformation 
extract_ci <- function(component_name, component_list) {
  est <- as.data.frame(component_list$est)
  se  <- as.data.frame(component_list$se)
  
  est$Parameter <- rownames(component_list$est)
  se$Parameter  <- rownames(component_list$se)
  
  df <- est %>%
    pivot_longer(-Parameter, names_to = "State", values_to = "Estimate") %>%
    left_join(
      pivot_longer(se, -Parameter, names_to = "State", values_to = "SE"),
      by = c("Parameter", "State")
    ) %>%
    mutate(
      Component = component_name,
      Estimate = round(Estimate, 3),
      SE = round(SE, 3)
    ) %>%
    # onversion en data.frame simple
    as.data.frame()  
  
  return(df)
}

# Application à chaque bloc
ci_all <- map2_dfr(names(ci_real), ci_real, extract_ci)

# Sélection finale 
param_df <- as.data.frame(ci_all)[, c("Component", "Parameter", "State", "Estimate", "SE")]

# Affichage
param_df


# Extraction des paramètres depuis mod_8$long_run
mle <- mod_8$long_run$mle

# On construit un data.frame à partir des paramètres utiles
param_df <- tibble(
  État = colnames(mle$step),  # typiquement "state 1", "state 2", "state 3"
  step_mean = round(mle$step["mean", ], 2),
  step_sd = round(mle$step["sd", ], 2),
  angle_concentration = round(mle$angle["concentration", ], 2),
  Prob_init = round(as.numeric(mle$delta), 4)
)

# Affichage du tableau
print(param_df)

# Extraire la matrice de transition estimée
gamma_hat <- round(mod_8$long_run$mle$gamma, 4)

# Afficher la matrice
print(gamma_hat)

# Matrice de transition estimée transformée
gamma_hat_trans <- matrix(c(
  0.788, 0.201, 0.011,
  0.088, 0.798, 0.114,
  0.010, 0.112, 0.878
), 
nrow = 3, byrow = TRUE)

# Ajouter les noms de lignes et colonnes (optionnel)
rownames(gamma_hat_trans) <- colnames(gamma_hat_trans) <- paste0("state", 1:3)

# Afficher la matrice
print(gamma_hat_trans)

## Distribution stationnaire

# Calcul du vecteur stationnaire (π) via la résolution de π * Gamma = π
eig <- eigen(t(gamma_hat_trans))

# Trouver le vecteur propre associé à la valeur propre 1
pi_stationnaire <- Re(eig$vectors[, which.max(Re(eig$values))])

# Normaliser pour que la somme fasse 1
pi_stationnaire <- pi_stationnaire / sum(pi_stationnaire)

# Nommer les états
names(pi_stationnaire) <- rownames(gamma_hat_trans)

# Afficher
round(pi_stationnaire, 3)

par(mfrow = c(1, 1))

# Représentation en camembert
pi_stationnaire <- c("Etat 1" = 0.189, "Etat 2" = 0.411, "Etat 3" = 0.400)

# Créer un camembert
pie(pi_stationnaire,
    col = c("#1f77b4", "#ff7f0e", "#2ca02c"),   # couleurs personnalisées
    main = "Distribution stationnaire des états",
    labels = paste(names(pi_stationnaire),
                   "\n", round(100 * pi_stationnaire, 1), "%"))



# Décodage par viterbi
df_HMM_3$step_reel <- sqrt(1 + df_HMM_3$step) - 1

# Décodage de la séquence la plus probable d'états
states_vit <- viterbi(mod_8$long_run)

# Ajout au jeu de données
df_HMM_3$state_viterbi <- states_vit
df_HMM_3$state_viterbi

df_HMM_3$state_viterbi_trans <- ifelse(
  df_HMM_3$state_viterbi == 1, 2,
  ifelse(df_HMM_3$state_viterbi == 2, 1, 3)
)

library(ggplot2)

ggplot(df_HMM_3, aes(x = t, y = step_reel, color = factor(state_viterbi_trans))) +
  geom_point(size = 2, alpha = 0.7) +
  scale_color_manual(
    values = c("1" = "#1f77b4", "2" = "#ff7f0e", "3" = "#2ca02c"),
    labels = c("État 1", "État 2", "État 3")
  ) +
  labs(
    title = "Décodage Viterbi du modèle HMM (3 états)",
    x = "Temps",
    y = "Vitesse (step)",
    color = "État Viterbi"
  ) +
  theme_minimal()

##### Visualisation de la trajectoire en fonction des états


ggplot(df_HMM_3, aes(x = x, y = y)) +
  # Tracé de la trajectoire avec couleur selon l'état Viterbi
  geom_path(aes(color = factor(state_viterbi)), linewidth = 1) +
  
  # Point de départ
  geom_point(data = df_HMM_3[1, ], aes(x = x, y = y), color = "black", size = 4, shape = 15) +
  annotate("text", x = df_HMM_3$x[1], y = df_HMM_3$y[1],
           label = "Début", hjust = -0.2, vjust = -0.5) +
  
  # Point de fin
  geom_point(data = df_HMM_3[nrow(df_HMM_3), ], aes(x = x, y = y), color = "black", size = 4, shape = 17) +
  annotate("text", x = df_HMM_3$x[nrow(df_HMM_3)], y = df_HMM_3$y[nrow(df_HMM_3)],
           label = "Fin", hjust = -0.2, vjust = 1.2) +
  
  # Couleurs manuelles pour les 3 états
  scale_color_manual(values = c("#1f77b4", "#ff7f0e", "#2ca02c"),
                     name = "État Viterbi",
                     labels = c("État 1", "État 2", "État 3")) +
  
  coord_equal() +
  labs(title = "Trajectoire spatiale colorée par état Viterbi",
       x = "Position X", y = "Position Y") +
  theme_minimal()



# Identifier les points de début et de fin
debut <- df_HMM_3 %>% slice(1)
fin <- df_HMM_3 %>% slice(n())

# Graphique de la trajectoire avec états colorés et étiquettes Début/Fin
ggplot(df_HMM_3, aes(x = x, y = y, color = as.factor(state_viterbi_trans))) +
  geom_point() +
  geom_text(data = debut, aes(x = x, y = y, label = "Début"), vjust = -1, color = "green", size = 4, inherit.aes = FALSE) +
  geom_text(data = fin, aes(x = x, y = y, label = "Fin"), vjust = -1, color = "red", size = 4, inherit.aes = FALSE) +
  scale_color_manual(
    name = "État",
    values = c("1" = "#1f77b4", "2" = "#ff7f0e", "3" = "#2ca02c")
  ) +
  theme_minimal() +
  labs(
    title = paste0("Trajectoire de la fourmi ", id, ", colorée par les états."),
    x = "Coordonnée X",
    y = "Coordonnée Y"
  ) +
  theme(plot.title = element_text(hjust = 0.5))

### Vérification de la séparation des états
mod_8$long_run$data$angle <- as.numeric(mod_8$long_run$data$angle)

plot(mod_8$long_run)

str(mod_8$long_run$data)
summary(mod_8$long_run$data)

# Inverser les noms d'état 1 et 2, et garder le 3
new_names <- c("state 2", "state 1", "state 3")

# Appliquer la nouvelle étiquette des états
mod_8$long_run$stateNames <- new_names

# Re-plot avec légende mise à jour
plot(mod_8$long_run)



###### Etude inter-parcours


##################### En utilisant la transformation (1 + step)^2 - 1 sur step

df_HMM_top10$step <- (1 + df_HMM_top10$step)^2 - 1

# Obtenir les IDs uniques
liste_ids <- unique(df_HMM_top10$ID)

# Créer une liste vide pour stocker les modèles
hmm_models_par_id <- list()

# Boucle d’ajustement HMM
for (id in liste_ids) {
  cat("Ajustement pour le parcours ID:", id, "\n")
  
  # Filtrer les données du parcours
  df_id <- df_HMM_top10 %>% filter(ID == id)
  class(df_id) <- c("momentuHMMData", "data.frame")
  
  # Ajustement du modèle
  mod_id <- HMM_SRLR(data = df_id, nbStates = 3, seed = 123)
  
  # Stockage dans la liste, avec le nom de l’ID
  hmm_models_par_id[[as.character(id)]] <- mod_id
}

## Fonction pour le test d'homogénéité
# Fonction de test chi2 pour un état j
test_chi2_state <- function(values, ses) {
  vi <- ses^2
  Xj <- sum(values/vi) / sum(1/vi)
  chi2 <- sum((values - Xj)^2 / vi)
  pval <- 1 - pchisq(chi2, df = length(values) - 1)
  list(Xj = Xj, chi2 = chi2, pval = pval)
}

# Fonction pour séparer valeur et SE
split_val_se <- function(x) {
  as.numeric(str_match(x, "([0-9\\.]+)")[,2]) -> val
  as.numeric(str_match(x, "\\(([0-9\\.]+)\\)")[,2]) -> se
  list(val = val, se = se)
}

## Extraction des kappa estimés (SE) pour tous les ID

# Extraire les kappas et SE pour chaque ID

extract_kappa_se <- function(mod) {
  kappas <- mod$long_run$mle$angle["concentration", ]
  se <- mod$long_run$CIreal$angle$se
  
  tibble::tibble(
    !!!setNames(
      paste0(round(kappas, 2), " (", round(se, 2), ")"),
      paste0("state_", seq_along(kappas))
    )
  )
}

# Appliquer à tous les modèles
kappa_table <- purrr::imap_dfr(
  hmm_models_par_id,
  ~ extract_kappa_se(.x) %>% dplyr::mutate(ID = .y),
  .id = NULL
) %>%
  dplyr::select(ID, dplyr::everything())

kappa_table

tab <- tibble::tribble(
  ~ID,   ~state_1,        ~state_2,        ~state_3,
  "62",  "2.65 (0.12)",   "16.51 (0.71)",  "46.62 (1.86)",
  "323", "2.37 (0.11)",   "11.83 (0.51)",  "31.18 (1.26)",
  "92",  "3.11 (0.13)",   "11.86 (0.48)",  "34.22 (1.32)",
  "108", "2.19 (0.09)",   "15.52 (0.64)",  "43.05 (1.49)",
  "74",  "3.17 (0.11)",   "11.75 (0.47)",  "28.86 (1.14)",
  "73",  "3.53 (0.13)",   "18.01 (0.66)",  "53.29 (1.70)",
  "259", "3.59 (0.09)",   "9.99 (0.36)",   "35.02 (1.31)",
  "58",  "2.79 (0.11)",   "14.70 (0.77)",  "26.32 (1.06)",
  "291", "2.69 (0.13)",   "6.34 (0.26)",   "17.02 (0.66)",
  "292", "2.86 (0.09)",   "6.18 (0.46)",   "17.87 (0.50)"
)


# Extraire pour chaque état
state1 <- split_val_se(tab$state_1)
state2 <- split_val_se(tab$state_2)
state3 <- split_val_se(tab$state_3)

# Calcul pour chaque état
res <- list(
  state_1 = test_chi2_state(state1$val, state1$se),
  state_2 = test_chi2_state(state2$val, state2$se),
  state_3 = test_chi2_state(state3$val, state3$se)
)

print(res)

# Pour la matrice de transition 

# Fonction pour extraire les probabilités de transition (est ± se)
extract_gamma_se <- function(mod) {
  est <- mod$long_run$CIreal$gamma$est
  se  <- mod$long_run$CIreal$gamma$se
  
  # Aplatir en vecteur avec noms explicites
  est_vec <- as.vector(est)
  se_vec  <- as.vector(se)
  
  names_vec <- paste0(
    rep(rownames(est), times = ncol(est)),
    "→",
    rep(colnames(est), each = nrow(est))
  )
  
  res <- setNames(
    paste0(round(est_vec, 2), " (", round(se_vec, 3), ")"),
    names_vec
  )
  
  return(as.data.frame(as.list(res)))
}

# Appliquer à tous les modèles
gamma_table <- purrr::imap_dfr(
  hmm_models_par_id,
  ~ extract_gamma_se(.x) %>% dplyr::mutate(ID = .y)
) %>%
  dplyr::select(ID, dplyr::everything())

gamma_table

library(tibble)
library(stringr)
library(dplyr)
library(purrr)

# Tableau pour les transitions
tab <- tibble::tribble(
  ~ID,   ~Etat1_Etat2,      ~Etat3_Etat2,      ~Etat2_Etat1,      ~Etat3_Etat1,      ~Etat2_Etat3,      ~Etat1_Etat3,
  "62",  "0.31 (0.021)",    "0.13 (0.011)",    "0.11 (0.008)",    "0.01 (0.003)",    "0.13 (0.012)",    "0.01 (0.007)",
  "323", "0.20 (0.018)",    "0.07 (0.008)",    "0.08 (0.008)",    "0.02 (0.004)",    "0.10 (0.009)",    "0.03 (0.008)",
  "92",  "0.24 (0.010)",    "0.10 (0.008)",    "0.11 (0.009)",    "0.09 (0.009)",    "0.10 (0.009)",    "0.02 (0.006)",
  "108", "0.13 (0.009)",    "0.11 (0.007)",    "0.28 (0.018)",    "0.19 (0.010)",    "0.10 (0.008)",    "0.04 (0.005)",
  "74",  "0.15 (0.011)",    "0.10 (0.009)",    "0.10 (0.007)",    "0.02 (0.003)",    "0.08 (0.008)",    "0.02 (0.006)",
  "73",  "0.20 (0.013)",    "0.11 (0.008)",    "0.09 (0.006)",    "0.09 (0.006)",    "0.10 (0.009)",    "0.03 (0.007)",
  "259", "0.07 (0.007)",    "0.00 (0.001)",    "0.07 (0.006)",    "0.05 (0.005)",    "0.00 (0.006)",    "0.05 (0.006)",
  "58",  "0.13 (0.013)",    "0.05 (0.008)",    "0.08 (0.008)",    "0.03 (0.004)",    "0.09 (0.011)",    "0.04 (0.008)",
  "291", "0.22 (0.024)",    "0.09 (0.009)",    "0.09 (0.010)",    "0.04 (0.007)",    "0.10 (0.012)",    "0.07 (0.008)",
  "292", "0.09 (0.008)",    "0.04 (0.004)",    "0.40 (0.036)",    "0.08 (0.005)",    "0.49 (0.036)",    "0.16 (0.011)"
)


library(dplyr)
library(stringr)
library(purrr)
library(tibble)

# --- Fonction pour séparer valeur et SE
split_val_se <- function(x) {
  val <- as.numeric(str_match(x, "([0-9\\.]+)")[,2])
  se  <- as.numeric(str_match(x, "\\(([0-9\\.]+)\\)")[,2])
  list(val = val, se = se)
}

# --- Fonction de test chi2 pour un état j
test_chi2_state <- function(values, ses) {
  vi   <- ses^2
  Xj   <- sum(values/vi) / sum(1/vi)
  chi2 <- sum((values - Xj)^2 / vi)
  pval <- 1 - pchisq(chi2, df = length(values) - 1)
  tibble(Xj = Xj, chi2 = chi2, pval = pval)
}

res <- tab %>%
  dplyr::select(-ID) %>%                                
  purrr::map(~ split_val_se(.x)) %>%                    
  purrr::map_df(~ test_chi2_state(.x$val, .x$se),       
                .id = "Transition")

print(res)




# Pour le paramètre de forme de step


## Fonction extraction moyenne (SE) pour les step

extract_step_mean <- function(mod) {
  est <- mod$long_run$mle$step       # 2 x nbStates (1 = mean, 2 = sd)
  se  <- mod$long_run$CIreal$step$se # même structure
  
  nbStates <- ncol(est)
  
  tibble::tibble(
    !!!setNames(
      paste0(
        round(est[1, ], 2), " (", round(se[1, ], 2), ")"
      ),
      paste0("state_", 1:nbStates)
    )
  )
}

## Appliquer à tous les parcours
step_mean_table <- purrr::imap_dfr(
  hmm_models_par_id,
  ~ extract_step_mean(.x) %>% dplyr::mutate(ID = .y),
  .id = NULL
) %>%
  dplyr::select(ID, dplyr::everything())

## Visualiser
step_mean_table

library(dplyr)
library(stringr)

# Création du tableau comme caractère
tab <- tibble::tribble(
  ~ID,   ~state_1,           ~state_2,           ~state_3,
  "62",  "91.89 (2.55)",     "163.57 (1.43)",    "221.28 (1.20)",
  "323", "38.79 (1.89)",     "105.78 (1.81)",    "183.74 (1.43)",
  "92",  "77.15 (2.31)",     "156.67 (1.77)",    "229.81 (1.31)",
  "108", "54.60 (2.05)",     "136.33 (1.67)",    "224.74 (1.38)",
  "74",  "50.34 (1.52)",     "129.11 (1.44)",    "202.62 (1.33)",
  "73",  "65.21 (2.04)",     "169.26 (1.66)",    "265.87 (1.61)",
  "259", "8.94 (0.20)",      "40.20 (0.90)",     "106.15 (1.02)",
  "58",  "37.01 (1.51)",     "101.04 (1.67)",    "181.09 (1.45)",
  "291", "80.63 (4.04)",     "87.14 (1.68)",     "162.37 (1.54)",
  "292", "118.13 (2.19)",    "133.46 (0.02)",    "200.63 (0.84)"
)



# Fonction pour séparer valeur et SE
split_val_se <- function(x) {
  as.numeric(str_match(x, "([0-9\\.]+)")[,2]) -> val
  as.numeric(str_match(x, "\\(([0-9\\.]+)\\)")[,2]) -> se
  list(val = val, se = se)
}

# Extraire pour chaque état
state1 <- split_val_se(tab$state_1)
state2 <- split_val_se(tab$state_2)
state3 <- split_val_se(tab$state_3)

# Fonction de test chi2 pour un état j
test_chi2_state <- function(values, ses) {
  vi <- ses^2
  Xj <- sum(values/vi) / sum(1/vi)
  chi2 <- sum((values - Xj)^2 / vi)
  pval <- 1 - pchisq(chi2, df = length(values) - 1)
  list(Xj = Xj, chi2 = chi2, pval = pval)
}

# Calcul pour chaque état
res <- list(
  state_1 = test_chi2_state(state1$val, state1$se),
  state_2 = test_chi2_state(state2$val, state2$se),
  state_3 = test_chi2_state(state3$val, state3$se)
)

print(res)



# Pour le paramètre d'echelle de step

## Extraction des écarts-types de step 

extract_step_sd <- function(mod) {
  est <- mod$long_run$mle$step       # matrice : 2 x nbStates (1ère ligne = mean, 2ème = sd)
  se  <- mod$long_run$CIreal$step$se # même structure
  
  nbStates <- ncol(est)
  
  tibble::tibble(
    !!!setNames(
      paste0(
        round(est[2, ], 2), " (", round(se[2, ], 2), ")"
      ),
      paste0("sd_state_", 1:nbStates)
    )
  )
}

## Application à tous les parcours
step_sd_table <- purrr::imap_dfr(
  hmm_models_par_id,
  ~ extract_step_sd(.x) %>% dplyr::mutate(ID = .y),
  .id = NULL
) %>%
  dplyr::select(ID, dplyr::everything())

## Visualiser
step_sd_table

library(tibble)

tab <- tibble::tribble(
  ~ID,   ~state_1,           ~state_2,           ~state_3,
  "62",  "62.56 (2.18)",     "32.07 (0.74)",     "35.32 (0.63)",
  "323", "38.57 (1.96)",     "32.91 (0.87)",     "41.96 (0.76)",
  "92",  "55.79 (1.86)",     "35.16 (0.79)",     "36.76 (0.66)",
  "108", "36.85 (0.90)",     "48.83 (2.11)",     "45.90 (0.78)",
  "74",  "41.44 (1.34)",     "30.23 (0.72)",     "35.49 (0.69)",
  "73",  "53.89 (1.91)",     "42.81 (0.87)",     "50.69 (0.85)",
  "259", "6.85 (0.19)",      "20.24 (0.54)",     "33.91 (0.60)",
  "58",  "33.85 (1.69)",     "32.80 (1.06)",     "48.71 (0.88)",
  "291", "99.26 (6.15)",     "33.28 (0.95)",     "44.75 (0.93)",
  "292", "76.42 (1.83)",     "0.36 (0.02)",      "45.15 (0.69)"
)


# Fonction pour séparer valeur et SE
split_val_se <- function(x) {
  as.numeric(str_match(x, "([0-9\\.]+)")[,2]) -> val
  as.numeric(str_match(x, "\\(([0-9\\.]+)\\)")[,2]) -> se
  list(val = val, se = se)
}

# Extraire pour chaque état
state1 <- split_val_se(tab$state_1)
state2 <- split_val_se(tab$state_2)
state3 <- split_val_se(tab$state_3)

# Fonction de test chi2 pour un état j
test_chi2_state <- function(values, ses) {
  vi <- ses^2
  Xj <- sum(values/vi) / sum(1/vi)
  chi2 <- sum((values - Xj)^2 / vi)
  pval <- 1 - pchisq(chi2, df = length(values) - 1)
  list(Xj = Xj, chi2 = chi2, pval = pval)
}

# Calcul pour chaque état
res1 <- list(
  state_1 = test_chi2_state(state1$val, state1$se),
  state_2 = test_chi2_state(state2$val, state2$se),
  state_3 = test_chi2_state(state3$val, state3$se)
)

print(res1)



# Modélisation des données avec la régression de Rivest et al. (2016)

# Chargement des packages

library(CircularRegression)
library(circular)
library(dplyr)
library(tibble)

## Etude intra-parcours

### Sélection de la base de données

# On garde une fourmi pour l'instant
id <- which.max(table(df$ID))
id

# Filtrer selon un id
df_reg_1 <- filter(df, 
                 ID == id)

# Fonction : conversion des angles dans [–π, π]

convert_to_minus_pi_pi <- function(theta) {
  ((theta + pi) %% (2 * pi)) - pi
}

# Séparation base entraînement / test (80/20, respect de l’ordre)

n <- nrow(df_reg_1)
train_index <- 1:floor(0.8 * n)
test_index <- (floor(0.8 * n) + 1):n
df_train <- df_reg_1[train_index, ]
df_test  <- df_reg_1[test_index, ]

# Stockage des modèles
results_list <- list()

# Boucle d'ajustement des modèles pour p = 1 à 10
for (p in 1:5) {
  df_train_auto <- autoregressivedata(df_train, "direction", p = p) %>% 
    na.omit()
  
  lag_vars <- paste0("direction_tm", 1:p)
  
  # Conversion des lags en circulaire
  for (var in lag_vars) {
    df_train_auto[[var]] <- circular(df_train_auto[[var]], 
                                     units = "radians", 
                                     template = "none")
  }
  
  # Ajouter une constante si p == 1
  if (p == 1) {
    df_train_auto$constante <- circular(rep(0, 
                                            nrow(df_train_auto)), 
                                        units = "radians", 
                                        template = "none")
    lag_vars <- c(lag_vars, "constante")
  }
  
  # Construction de la formule
  formula_str <- paste("direction ~", 
                       paste(lag_vars,
                             collapse = " + "))
  formula_obj <- as.formula(formula_str)
  
  # Ajustement du modèle
  fit <- consensus(formula = formula_obj, 
                   data = df_train_auto)
  
  results_list[[paste0("p_", p)]] <- fit
  
  cat("Modèle pour p =", p, "\n")
  
  print(summary(fit))
  
  cat("\n---------------------------\n")
}

# Évaluation des modèles sur la base test avec erreur cosinus

predict_consensus <- function(fit, newdata) {
  # Récupération des coefficients
  coef_regress <- coef(fit)
  coef_names <- names(coef_regress)
  
  # Identifier les lags (tous les noms sauf "constante")
  lag_vars <- setdiff(coef_names, "constante")
  
  # Vérifier que les colonnes existent dans newdata
  if (!all(lag_vars %in% colnames(newdata))) {
    stop("Les colonnes suivantes sont manquantes dans newdata: ", 
         paste(setdiff(lag_vars, colnames(newdata)), collapse = ", "))
  }
  
  # Construction de la matrice des prédicteurs
  X <- as.matrix(newdata[, lag_vars, drop = FALSE])
  
  # Ajouter la constante si présente
  if ("constante" %in% coef_names) {
    X <- cbind(constante = 1, X)
  }
  
  # Vérification dimensions
  if (ncol(X) != length(coef_regress)) {
    stop("Mismatch dimensions entre X et les coefficients")
  }
  
  # Calcul de la somme pondérée des sinus et cosinus
  sin_part <- X %*% sin(coef_regress)
  cos_part <- X %*% cos(coef_regress)
  
  # Prédiction circulaire finale
  y_pred <- atan2(sin_part, cos_part)
  
  # Retour
  return(as.numeric(y_pred))
}


errors <- list()

for (p in 1:5) {
  # Préparer les données auto-régressives
  df_test_auto <- autoregressivedata(df_test, 
                                     "direction", 
                                     p = p) %>% 
    na.omit()
  
  # Conversion des lags en [-pi, pi]
  lag_vars <- paste0("direction_tm", 1:p)
  for (var in lag_vars) {
    df_test_auto[[var]] <- convert_to_minus_pi_pi(df_test_auto[[var]])
  }
  
  # Modèle
  fit <- results_list[[paste0("p_", p)]]
  
  # Prédictions circulaires correctes
  y_pred <- predict_consensus(fit, df_test_auto)
  
  # Vraies valeurs
  y_true <- convert_to_minus_pi_pi(df_test_auto$direction)
  
  # Erreur cosinus moyenne
  mean_angle_error <- function(true, pred) {
    diffs <- true - pred
    mean(cos(diffs))
  }
  
  err <- mean_angle_error(y_true, y_pred)
  errors[[paste0("p_", p)]] <- err
  
  cat("Erreur cosinus moyenne pour p =", p, ":", err, "\n")
}

# Résumé des erreurs
errors_df <- tibble(
  p = 1:5,
  MeanCosineError = unlist(errors)
)

print(errors_df)

# Résumé AR(2)

df_train <- autoregressivedata(df_train, "direction", p = 2)

fit_AR2 <- consensus(formula = direction ~ direction_tm1 + direction_tm2, data = df_train)
# Affichage résumé
print(summary(fit_AR2))

#### Etude inter-parcours

# Sélection de la base de données pour les HMM 

## Liste ordonnée du nombre d'observation par parcours

nb_par_parcours <- sort(table(df$ID), 
                        decreasing = TRUE)
nb_par_parcours

## Choisir les 10 parcours les plus longs

top10_parcours <- head(nb_par_parcours, 10) 

## Récupérer l'identifiant des 10 parcours les plus longs

top10_ids <- names(top10_parcours) 

## Top 10 des parcours les plus long

df_reg_2 <- df[df$ID %in% top10_ids,]

# Fonction : conversion des angles dans [–π, π]
convert_to_minus_pi_pi <- function(theta) {
  ((theta + pi) %% (2 * pi)) - pi
}

# Fonction pour prédictions circulaires à partir d'un modèle consensus
predict_consensus <- function(fit, newdata) {
  coef_regress <- coef(fit)
  coef_names <- names(coef_regress)
  lag_vars <- setdiff(coef_names, "constante")
  
  X <- as.matrix(newdata[, lag_vars, drop = FALSE])
  if ("constante" %in% coef_names) X <- cbind(constante = 1, X)
  
  sin_part <- X %*% sin(coef_regress)
  cos_part <- X %*% cos(coef_regress)
  y_pred <- atan2(sin_part, cos_part)
  
  return(as.numeric(y_pred))
}

# IDs des 10 parcours les plus longs
liste_ids <- unique(df_reg_2$ID)

# Tableau vide pour stocker les MCE
results_table <- matrix(NA, nrow = length(liste_ids), ncol = 5)
rownames(results_table) <- liste_ids
colnames(results_table) <- paste0("p_", 1:5)

for (id in liste_ids) {
  df_id <- df_reg_2[df_reg_2$ID == id, ]
  
  # Séparer train/test pour ce parcours (80/20)
  n <- nrow(df_id)
  train_index <- 1:floor(0.8 * n)
  test_index <- (floor(0.8 * n) + 1):n
  df_train <- df_id[train_index, ]
  df_test  <- df_id[test_index, ]
  
  for (p in 1:5) {
    # Préparer données auto-régressives
    df_train_auto <- autoregressivedata(df_train, "direction", p = p) %>% na.omit()
    df_test_auto  <- autoregressivedata(df_test,  "direction", p = p) %>% na.omit()
    
    lag_vars <- paste0("direction_tm", 1:p)
    for (var in lag_vars) {
      df_train_auto[[var]] <- convert_to_minus_pi_pi(df_train_auto[[var]])
      df_test_auto[[var]]  <- convert_to_minus_pi_pi(df_test_auto[[var]])
    }
    
    # Ajouter constante si p == 1
    if (p == 1) {
      df_train_auto$constante <- circular(rep(0, nrow(df_train_auto)),
                                          units = "radians", template = "none")
      df_test_auto$constante  <- circular(rep(0, nrow(df_test_auto)),
                                          units = "radians", template = "none")
      lag_vars <- c(lag_vars, "constante")
    }
    
    # Construire la formule et entraîner le modèle sur train
    formula_str <- paste("direction ~", paste(lag_vars, collapse = " + "))
    formula_obj <- as.formula(formula_str)
    fit <- consensus(formula = formula_obj, data = df_train_auto)
    
    # Prédictions sur test
    y_pred <- predict_consensus(fit, df_test_auto)
    y_true <- convert_to_minus_pi_pi(df_test_auto$direction)
    
    # Erreur cosinus moyenne
    mean_angle_error <- function(true, pred) mean(cos(true - pred))
    err <- round(mean_angle_error(y_true, y_pred), 3)
    
    # Stocker dans le tableau
    row_idx <- match(id, rownames(results_table))
    results_table[row_idx, paste0("p_", p)] <- err
  }
}

# Transformer en tibble pour lisibilité
results_df <- as.data.frame(results_table)
results_df <- tibble::rownames_to_column(results_df, var = "ID")
print(results_df)


results_summary <- results_df %>%
  rowwise() %>%
  mutate(
    Best_MCE = max(c_across(p_1:p_5)),                  
    Best_p   = which.max(c_across(p_1:p_5))            
  ) %>%
  ungroup()

# Affichage
print(results_summary)
