# Chargement des packages

library(CircularRegression)
library(circular)
library(dplyr)
library(tibble)
library(purrr)
library(ggplot2)

# Chargement et préparation des données

# Sélection du fichier CSV
df <- read.table(file.choose(),
                 header = TRUE,
                 sep = ",",
                 stringsAsFactors = FALSE)



# Conversion d’un angle en radians dans [–π, π]
convert_to_minus_pi_pi <- function(theta) {
  # Ramène tout angle (theta) dans l’intervalle [-π, π]
  # 1. Ajoute π → décale l’angle pour éviter les valeurs négatives
  # 2. %% (modulo 2π) → ramène dans [0, 2π)
  # 3. Soustrait π → déplace à nouveau pour obtenir [-π, π)
  ((theta + pi) %% (2 * pi)) - pi
}

# Calcul du déplacement, direction et angle entre positions successives
compute_step_angle <- function(data) {
  data %>%
    arrange(t) %>%                     # Trie les observations par temps croissant
    mutate(
      dx = x - lag(x),                 # Différence de position en x (déplacement horizontal)
      dy = y - lag(y),                 # Différence de position en y (déplacement vertical)
      dt = t - lag(t),                 # Intervalle de temps entre deux observations
      direction = atan2(dy, dx),       # Angle de déplacement (direction en radians)
      step = sqrt(dx^2 + dy^2) / dt,   # Vitesse ou longueur du pas (distance / temps)
      angle = direction - lag(direction),  # Variation angulaire entre deux directions successives
      angle = convert_to_minus_pi_pi(angle) # Ramène l’angle de variation dans [-π, π]
    )
}

# Préparation finale du jeu de données
df <- df %>%
  mutate(ID = id) %>%                  # Renomme la colonne 'id' en 'ID'
  dplyr::select(ID, x, y, t) %>%       # Sélectionne uniquement les colonnes nécessaires
  group_by(ID) %>%                     # Traite chaque individu séparément
  compute_step_angle() %>%             # Calcule les déplacements et angles pour chaque trajectoire
  ungroup()                            # Supprime la structure de regroupement


# Nettoyage des données manquantes

df <- df %>% na.omit()


## Liste ordonnée du nombre d'observation par parcours
nb_par_parcours <- sort(table(df$ID), decreasing = TRUE)
nb_par_parcours

## Choisir les 10 parcours les plus longs
top10_parcours <- head(nb_par_parcours, 10)

## Récupérer l'identifiant des 10 parcours les plus longs
top10_ids <- names(top10_parcours)

# Créer une liste de 10 dataframes, un par parcours
bases_parcours <- lapply(top10_ids, function(id) {
  df[df$ID == id, ]
})

# Nommer chaque élément de la liste
names(bases_parcours) <- paste0("parcours_", top10_ids)

# Afficher les noms des bases créées
names(bases_parcours)

#"parcours_73"  "parcours_259" "parcours_292" "parcours_74" 
#"parcours_92"  "parcours_108" "parcours_62"  "parcours_58" 
# "parcours_291" "parcours_323"
df_sel <- bases_parcours[["parcours_73"]]


# ============================================================
# 1. Générer les lags 1 à 5 puis supprimer les 5 premières obs
# ============================================================

# Génération des lags 1 à 5
df_lag <- autoregressivedata(df_sel, "direction", p = 5)

# Suppression des 5 premières observations après génération des lags
df_lag <- df_lag[-c(1:5), ]   

# ============================================================
# 2. Split aléatoire 80% / 20%
# ============================================================
set.seed(123)
n <- nrow(df_lag)

idx_train <- sample.int(n, floor(0.8 * n))
idx_test  <- setdiff(seq_len(n), idx_train)

train <- df_lag[idx_train, ]
test  <- df_lag[idx_test, ]


# ============================================================
# 3. Fonction dynamique pour ajuster le modèle consensus
# ============================================================
fit_consensus_dynamic <- function(train, p) {
  
  # ------------------------------------------------------------
  # 1. Génération des noms des variables laggées
  # ------------------------------------------------------------
  # On crée automatiquement les noms des variables direction_tm1,
  # direction_tm2, ..., direction_tmp en fonction de la valeur de p.
  # Cela permet de définir un modèle dynamique sans écrire les lags à la main.
  lag_vars <- paste0("direction_tm", 1:p)
  
  # ------------------------------------------------------------
  # 2. Construction de la formule du modèle
  # ------------------------------------------------------------
  # On construit une formule de la forme :
  #   direction ~ direction_tm1 + direction_tm2 + ... + direction_tmp
  # La fonction paste() assemble les noms des lags, puis as.formula()
  # convertit la chaîne de caractères en véritable formule R.
  form <- as.formula(
    paste("direction ~", paste(lag_vars, collapse = " + "))
  )
  
  # ------------------------------------------------------------
  # 3. Ajustement du modèle consensus
  # ------------------------------------------------------------
  # On appelle la fonction consensus() en lui fournissant la formule
  # dynamique et les données d'entraînement. La fonction consensus
  # réalise un modèle agrégateur (ou ensembliste).
  # La fonction renvoie directement le modèle ajusté.
  consensus(formula = form, data = train)
}



# ============================================================
# 4. Fonction dynamique pour faire la prédiction
# ============================================================
predict_consensus_dynamic <- function(model, test, p) {
  
  # ------------------------------------------------------------
  # 1. Génération des noms des variables laggées
  # ------------------------------------------------------------
  # Comme dans la fonction d'ajustement, on recrée les noms des
  # variables de retard direction_tm1, ..., direction_tmp.
  # Cela garantit la cohérence entre le modèle et les données test.
  lag_vars <- paste0("direction_tm", 1:p)
  
  # ------------------------------------------------------------
  # 2. Extraction des coefficients correspondants aux lags
  # ------------------------------------------------------------
  # On récupère uniquement les coefficients du modèle associés aux
  # variables direction_tmi. Les autres coefficients (intercept, etc.)
  # ne sont pas utilisés dans la prédiction angulaire consensus.
  W <- coef(model)[lag_vars]
  
  # ------------------------------------------------------------
  # 3. Construction de la matrice des prédicteurs pour les données test
  # ------------------------------------------------------------
  # On extrait les colonnes laggées du jeu de test et on les convertit
  # en matrice numérique pour faciliter les opérations matricielles.
  X <- as.matrix(test[, lag_vars])
  
  # ------------------------------------------------------------
  # 4. Calcul des composantes cosinus et sinus pondérées
  # ------------------------------------------------------------
  # Le modèle consensus repose sur la combinaison pondérée de transformations
  # trigonométriques des lags :
  #   C = Σ w_i * cos(direction_tmi)
  #   S = Σ w_i * sin(direction_tmi)
  # Ces composantes seront ensuite utilisées pour reconstituer un angle.
  C <- as.numeric(cos(X) %*% W)
  S <- as.numeric(sin(X) %*% W)
  
  # ------------------------------------------------------------
  # 5. Prédiction de l'angle via atan2
  # ------------------------------------------------------------
  # atan2(S, C) renvoie l'angle prédictif final en tenant compte
  # correctement du quadrant. C'est la reconstruction de l'angle
  # à partir de ses composantes S (sinus) et C (cosinus).
  atan2(S, C)
}



# ============================================================
# 5. Marche aléatoire (p = 1)
# ============================================================
predict_rw <- function(test) {
  
  # ------------------------------------------------------------
  # 1. Modèle marche aléatoire
  # ------------------------------------------------------------
  # Le principe du modèle de marche aléatoire appliqué ici est très simple :
  # la meilleure prédiction de la direction future est la direction
  # de la période immédiatement précédente.
  #Autrement dit :
  #   direction_hat_t = direction_{t-1}
  #La fonction suppose donc que le jeu de test contient
  # une colonne : direction_tm1
  # représentant l'angle observé à t-1.
  
  # ------------------------------------------------------------
  # 2. Retourne la prédiction
  # ------------------------------------------------------------
  # On extrait simplement la variable de retard direction_tm1
  # et on la convertit en vecteur numérique pour assurer une
  # sortie propre et compatible avec les traitements suivants.
  as.numeric(test$direction_tm1)
}



# ============================================================
# 6. Mesure de similarité
# ============================================================
similarity <- function(obs, pred) {
  
  # ------------------------------------------------------------
  # 1. Objectif de la fonction
  # ------------------------------------------------------------
  # La fonction calcule une mesure de similarité entre deux séries
  # d'angles : les observations (obs) et les prédictions (pred).
  #
  # Comme les données angulaires sont périodiques, on ne peut pas
  # mesurer l'erreur avec une simple différence linéaire.
  # On utilise donc la similarité circulaire :
  #
  #        sim = mean( cos( obs - pred ) )
  #
  # - La valeur est comprise entre -1 et 1
  # - sim = 1  → prédictions identiques aux observations
  # - sim = 0  → aucune correspondance directionnelle moyenne
  # - sim = -1 → opposition parfaite (180° de décalage)
  
  # ------------------------------------------------------------
  # 2. Calcul de la similarité circulaire
  # ------------------------------------------------------------
  # On prend la différence angulaire (obs - pred), on applique
  # le cosinus, puis on moyenne pour obtenir une mesure globale
  # de cohérence entre directions observées et prédites.
  mean(cos(obs - pred))
}



# ============================================================
# 7. Boucle p = 1..5
# ============================================================
# L'angle de déplacement observé
y_true <- as.numeric(test$direction)

# Initialisation de l'objet qui doit stocker les scores
scores <- numeric(5)

# Score pour p=1
scores[1] <- similarity(y_true, predict_rw(test))

# Score pour p = 2..5 modèles consensus
for (p in 2:5) {
  # Entrainement du modèles pour chaque p
  fit_p <- fit_consensus_dynamic(train, p)
  # Calcul des prédiction 
  pred_p <- predict_consensus_dynamic(fit_p, test, p)
  # Calcul des scores pour chaque modèle
  scores[p] <- similarity(y_true, pred_p)
}

# ============================================================
# 8. Résultat final
# ============================================================
resultats <- tibble(
  # Ordre du modèle
  p = 1:5,
  # Le nombre d'observations de la base d'entrainement
  n_train = nrow(train),
  # Le nombre d'observations de la base de test
  n_test = nrow(test),
  # Score pour chaque modèle
  MeanCosine = scores
)

# Affichage des résultats
as.data.frame(resultats)


# ============================================================
# Ajustement du modèle consensus (ordre 5)
# ============================================================

# Ajustement avec la fonction consensus()
fit_consensus_4 <- consensus(formula = direction ~ direction_tm1 + direction_tm2 + direction_tm3 + direction_tm4, data = train)

# ============================================================
# Résumé du modèle ajusté
# ============================================================
summary(fit_consensus_4)
  