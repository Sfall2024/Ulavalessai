# Chargement des librairies
library(dplyr)
library(tibble)
library(purrr)
library(ggplot2)
library(fitdistrplus)
library(circular)
library(moments)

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
df_anal_exp <- df %>%
  mutate(ID = id) %>%
  dplyr::select(ID, x, y, t) %>%
  group_by(ID) %>%
  compute_step_angle()

# On garde une fourmi pour l'instant
id <- which.max(table(df_anal_exp$ID))
id

# Filtrer selon un id
df_anal_exp <- filter(df_anal_exp, 
                      ID == id) %>% na.omit()

# Trajectoire

# Identifier les points de début et de fin
debut <- df_anal_exp %>% slice(1)
fin <- df_anal_exp %>% slice(n())

# Graphique de la trajectoire avec labels
ggplot(df_anal_exp, 
       aes(x = x, y = y)) +
  geom_point() +
  geom_text(data = debut, 
            aes(label = "Début"), 
            vjust = -1, 
            color = "green", 
            size = 4) +
  geom_text(data = fin, 
            aes(label = "Fin"), 
            vjust = -1, 
            color = "red", 
            size = 4) +
  theme_minimal() +
  labs(
    title = paste0("Trajectoire de la fourmi ", id),
    x = "Coordonnée X",
    y = "Coordonnée Y"
  ) +
  theme(plot.title = element_text(hjust = 0.5))

# Analyse univariée:

# Statistique descriptive de la variable step

step_stats <- data.frame(
  Paramètre = c("Moyenne", 
                "Médiane", 
                "Variance", 
                "Écart-type", 
                "Minimum", 
                "Maximum", 
                "IQR"),
  Valeur = c(
    mean(df_anal_exp$step),
    median(df_anal_exp$step),
    var(df_anal_exp$step),
    sd(df_anal_exp$step),
    min(df_anal_exp$step),
    max(df_anal_exp$step),
    IQR(df_anal_exp$step)
  )
)

# Affichage du tableau
print(step_stats, row.names = FALSE)

# Représentation graphique de la variable step

# Histogramme avec ggplot2
ggplot(df_anal_exp, 
       aes(x = step)) +
  geom_histogram(binwidth = 1, 
                 fill = "steelblue", 
                 color = "white") +
  labs(title = "Histogramme de la variable step",
       x = "Vitesse (step)",
       y = "Fréquence") +
  theme_minimal()

# Boxplot avec ggplot2
ggplot(df_anal_exp, 
       aes(x = step)) +
  geom_boxplot(fill = "lightgreen", 
               color = "darkgreen") +
  labs(title = "Boxplot de la variable step",
       x = "Vitesse (step)") +
  theme_minimal()


# Asymétrie (skewness)
skew <- skewness(df_anal_exp$step)

# Aplatissement (kurtosis)
kurt <- kurtosis(df_anal_exp$step)

# Résumé dans un tableau
skew_kurt_table <- data.frame(
  Indicateur = c("Skewness", "Kurtosis"),
  Valeur = round(c(skew, kurt), 4)
)

print(skew_kurt_table, row.names = FALSE)

# Ajustement de la loi Gamma
fit_gamma <- fitdist(df_anal_exp$step, 
                     "gamma", 
                     method = "mle")
# Résumé de l'objet obtenu

summary(fit_gamma)


##################### En utilisant la transformation (1 + step)^2 - 1 sur step

df_anal_exp_1 <- df_anal_exp
df_anal_exp_1$step <- (1 + df_anal_exp_1$step)^2 - 1

# Statistique descriptive de la variable step

step_stats <- data.frame(
  Paramètre = c("Moyenne", 
                "Médiane", 
                "Variance", 
                "Écart-type", 
                "Minimum", 
                "Maximum", 
                "IQR"),
  Valeur = c(
    mean(df_anal_exp_1$step),
    median(df_anal_exp_1$step),
    var(df_anal_exp_1$step),
    sd(df_anal_exp_1$step),
    min(df_anal_exp_1$step),
    max(df_anal_exp_1$step),
    IQR(df_anal_exp_1$step)
  )
)

# Affichage du tableau
print(step_stats, row.names = FALSE)

# Représentation graphique de la variable step

library(ggplot2)
library(dplyr)

# Transformation et filtrage
df_anal_exp_1 <- df_anal_exp_1 %>%
  # enlève les 1% plus grands
  filter(step < quantile(step, 0.99, na.rm = TRUE))

# Histogramme propre
ggplot(df_anal_exp_1, aes(x = step)) +
  geom_histogram(binwidth = 10, fill = "steelblue", color = "white") +
  labs(
    title = "Histogramme de la variable step transformée (valeurs extrêmes exclues)",
    x = "Vitesse (step) transformée",
    y = "Fréquence"
  ) +
  theme_minimal()


# Boxplot avec ggplot2
ggplot(df_anal_exp_1, 
       aes(x = step)) +
  geom_boxplot(fill = "lightgreen", 
               color = "darkgreen") +
  labs(title = "Boxplot de la variable step",
       x = "Vitesse (step) transformée") +
  theme_minimal()



# Asymétrie (skewness)
skew <- skewness(df_anal_exp_1$step)

# Aplatissement (kurtosis)
kurt <- kurtosis(df_anal_exp_1$step)

# Résumé dans un tableau
skew_kurt_table <- data.frame(
  Indicateur = c("Skewness", "Kurtosis"),
  Valeur = round(c(skew, kurt), 4)
)

print(skew_kurt_table, row.names = FALSE)

# Ajustement de la loi Gamma
fit_gamma <- fitdist(df_anal_exp_1$step, 
                     "gamma", 
                     method = "mle")
# Résumé de l'objet obtenu

summary(fit_gamma)



## Pour la variable circulaire portant sur les angles de déplacement

# Statistique descriptives
df_anal_exp$direction <- as.circular(df_anal_exp$direction)
sum <- summary(df_anal_exp$direction)
sum

# Diagramme circulaire

plot(df_anal_exp$direction,
     stack = TRUE,
     cex = 0.7,
     tcl.text = 0.2)

circular::rose.diag(
  df_anal_exp$direction,
  bins = 30,
  col = "grey",
  prop = 1.8,
  shrink = 1,
  add = TRUE,
  axes = FALSE,
  control.circle = circle.control(lty = 0)  # cercle invisible
)

arrows(
  x0 = 0,
  y0 = 0,
  x1 = sum[8] * cos(sum[5]),
  y1 = sum[8] * sin(sum[5]),
  col = 'red',
  lty = 1
)

# Estimation de la loi de von Mises

fit <- mle.vonmises(df_anal_exp$direction)
print(fit)

A1(fit$kappa) 


plot(
  df_anal_exp$direction,
  stack = TRUE,
  cex = 0.7,
  tcl.text = 0.2,
  #ylim = c(0, 2),
  #xlim = c(-1.5, 0.2)
)
ff <- function(x)
  dvonmises(x, mu = fit$mu, kappa = fit$kappa)
curve.circular(
  ff,
  join = TRUE,
  add = TRUE,
  #xlim = c(-1.5, 0.2),
  #ylim = c(0, 2),
  tcl.text = 0.2,
  cex = 0.7,
  col = "red"
)

## Analyse de la série

rolling_circular_mean <- function(angles, window = 50) {
  n <- length(angles)
  res <- rep(NA, n)
  
  angles_circ <- circular(angles, 
                          units = "radians", 
                          modulo = "asis", 
                          zero = 0, 
                          rotation = "counter")
  
  for (i in seq(window, n)) {
    sub_window <- angles_circ[(i - window + 1):i]
    res[i] <- as.numeric(mean.circular(sub_window))
  }
  
  return(res)
}

# Appliquer avec w = 50
mean_roll_w50 <- rolling_circular_mean(df_anal_exp$direction, 
                                       window = 50)

# Tracer les résultats
plot(df_anal_exp$direction, 
     type = "l", 
     col = "gray", 
     main = "Direction avec moyenne circulaire glissante (w = 50)", 
     xlab = "Temps", 
     ylab = "Direction (rad)")
lines(mean_roll_w50, 
      col = "blue", 
      lwd = 2)
legend("bottomleft", 
       legend = "Moyenne glissante (w = 50)",
       col = "blue", 
       lty = 1, 
       lwd = 2, 
       bty = "n", 
       cex = 0.8)

## Pour la variable circulaire portant sur les turning angles

# Statistique descriptives
df_anal_exp$angle <- as.circular(df_anal_exp$angle)
sum <- summary(df_anal_exp$angle)
sum

# Diagramme circulaire

plot(df_anal_exp$angle,
     stack = TRUE,
     cex = 0.7,
     tcl.text = 0.2)

circular::rose.diag(
  df_anal_exp$angle,
  bins = 30,
  col = "grey",
  prop = 1.8,
  shrink = 1,
  add = TRUE,
  axes = FALSE,
  control.circle = circle.control(lty = 0)  # cercle invisible
)

arrows(
  x0 = 0,
  y0 = 0,
  x1 = sum[8] * cos(sum[5]),
  y1 = sum[8] * sin(sum[5]),
  col = 'red',
  lty = 1
)

# Estimation de la loi de von Mises

fit <- mle.vonmises(df_anal_exp$angle)
print(fit)

A1(fit$kappa) 


plot(
  df_anal_exp$angle,
  stack = TRUE,
  cex = 0.7,
  tcl.text = 0.2,
  #ylim = c(0, 2),
  #xlim = c(-1.5, 0.2)
)
ff <- function(x)
  dvonmises(x, mu = fit$mu, kappa = fit$kappa)
curve.circular(
  ff,
  join = TRUE,
  add = TRUE,
  #xlim = c(-1.5, 0.2),
  #ylim = c(0, 2),
  tcl.text = 0.2,
  cex = 0.7,
  col = "red"
)


# Analyse bivariée

## Scatter plot avec angle en degrès

# Conversion des angles en degrés
df_anal_exp$angle_deg <- df_anal_exp$angle * 180 / pi

# Tracé du nuage de points
ggplot(df_anal_exp, aes(x = step, y = as.numeric(angle_deg))) +
  geom_point(alpha = 0.4, color = "green") +
  labs(
    title = "Nuage de points : Vitesse vs Turning Angle (en degrés)",
    x = "Vitesse",
    y = "Turning Angle (°)"
  ) +
  theme_minimal()

# Résumé statistique pour chaque échantillon

# 1. Découper step en classes selon les quantiles
df_anal_exp <- df_anal_exp %>%
  mutate(step_class = cut(
    step,
    breaks = quantile(step, probs = seq(0, 1, 0.25), na.rm = TRUE),
    include.lowest = TRUE,
    labels = c("Q1", "Q2", "Q3", "Q4")
  ))

# 2. Calcul moyenne directionnelle et R̄ pour chaque classe
result_table <- df_anal_exp %>%
  group_by(step_class) %>%
  summarise(
    n = n(),
    mean_dir = mean.circular(angle),     # moyenne directionnelle
    R_bar = rho.circular(angle)          # longueur résultante moyenne
  ) %>%
  ungroup()

# 3. Arrondir les résultats pour le tableau
result_table$mean_dir <- round(as.numeric(result_table$mean_dir), 4)
result_table$R_bar <- round(result_table$R_bar, 4)

# 4. Affichage
print(result_table)

