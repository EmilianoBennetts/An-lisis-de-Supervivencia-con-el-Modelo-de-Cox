#librerias
library(survival)
library(glue)
library(KMsurv)
library(MASS)
library(flexsurv)
library(graphics)
library(survminer)
library(ggplot2)

#gama de colores uady
dir.create("figuras", showWarnings = FALSE)

uady_navy  <- "#0B2545"  # Azul marino UADY
uady_slate <- "#4A6B8A"  # Azul pizarra UADY
uady_gold  <- "#B8913D"  # Dorado UADY
uady_alert <- "#8C2D19"  # Terracota de contraste / referencia
uady_text  <- "#1F2937"  # Gris oscuro para textos y ejes
uady_grid  <- "#E5E7EB"  # Gris claro para cuadrícula

# ========================================================
# Análisis exploratorio
# ========================================================
data <- read.csv("datosEmilianoBennets.csv")
#data <- datosEmilianoBennets
data$id <- NULL
data$tipo <- NULL
 
sum(is.na(data)) # hay NAs?

summary(data) 
# se 

to_factor <- c("edad_emision", "fumador", "genero","producto")
data[to_factor] <- lapply(data[to_factor], factor)

# Fijar categorías de referencia exactas
data$edad_emision <- relevel(data$edad_emision, ref = "60-65")
data$genero       <- relevel(data$genero, ref = "Masculino")
data$fumador      <- relevel(data$fumador, ref = "No fumador")
data$producto     <- relevel(data$producto, ref = "Temporal")

str(data)
n <-nrow(data) # 1000
n

n_censuras <- sum(data$estatus == 0)
porcentaje_censuras <- round(n_censuras/n, 4)
glue("Número de censuras: {n_censuras}")
glue("Porcentaje de censuras: {porcentaje_censuras * 100}%")

data.surv <- Surv(data$tiempo_meses, data$estatus)
summary(data.surv)
str(data.surv)

#grafica de Kaplan-Meier global
data.km <- survfit(
  Surv(tiempo_meses, estatus) ~ 1,
  type = "kaplan-meier",
  data = data,
  conf.type = "plain"
)
print(data.km)

par(mar = c(4.5, 4.5, 3, 1.5), family = "sans")

plot(
  data.km,
  col      = uady_navy,
  lwd      = 2.3,
  bty      = "l",
  las      = 1,
  ylim     = c(0, 1.02),
  xlab     = "Tiempo de vida (meses)",
  ylab     = "Probabilidad de supervivencia",
  main     = "Curva de supervivencia global de Kaplan-Meier",
  col.main = uady_navy,
  col.lab  = uady_text,
  col.axis = uady_text,
  cex.main = 1.15,
  cex.lab  = 1.0,
  cex.axis = 0.9
)
grid(nx = NA, ny = NULL, col = uady_grid, lty = 1)
legend(
  "topright",
  legend   = c("Estimación Kaplan-Meier", "IC 95%"),
  col      = c(uady_navy, uady_navy),
  lty      = c(1, 2),
  lwd      = c(2.3, 1.5),
  bty      = "n",
  cex      = 0.9,
  text.col = uady_text
)


# Paleta institucional UADY (4 tonos contrastantes)
colores_uady <- c(
  "#0B2545",  # Azul marino UADY (Temporal)
  "#B8913D",  # Dorado UADY (Otro)
  "#4A6B8A",  # Azul pizarra UADY (Vida entera)
  "#8C2D19"   # Terracota oscuro de contraste (Vida universal)
)
tipos_linea <- c(1, 2, 4, 3)

# Ajuste Kaplan-Meier por producto
data.km.producto <- survfit(
  Surv(tiempo_meses, estatus) ~ producto,
  type = "kaplan-meier",
  data = data,
  conf.type = "plain"
)

par(mar = c(4.5, 4.5, 3, 1.5), family = "sans")
plot(
  data.km.producto,
  col      = colores_uady,
  lty      = tipos_linea,
  lwd      = 2.3,
  bty      = "l",
  las      = 1,
  ylim     = c(0, 1.02),
  xlab     = "Tiempo de vida (meses)",
  ylab     = "Probabilidad de supervivencia",
  main     = "Curvas de supervivencia de Kaplan-Meier según producto",
  col.main = "#0B2545",
  col.lab  = "#1F2937",
  col.axis = "#1F2937",
  cex.main = 1.15,
  cex.lab  = 1.0,
  cex.axis = 0.9
)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
legend(
  "topright",
  title    = "Tipo de producto",
  legend   = levels(data$producto),
  col      = colores_uady,
  lty      = tipos_linea,
  lwd      = 2.3,
  bty      = "n",
  cex      = 0.9,
  text.col = "#1F2937"
)


#prueba de log-rank para comparar las curvas de supervivencia entre los grupos de producto
survdiff(
    Surv(tiempo_meses, estatus) ~ producto, 
    data = data, 
    rho= 0
)
pairwise_survdiff(
    Surv(tiempo_meses, estatus) ~ producto, 
    data = data, 
    p.adjust.method = "bonferroni"
)


#----------------------------------------------
# 2.ALGORITMO DE COLLETE PARA EL MODELO DE COX
#----------------------------------------------

variables_completas <- as.formula("Surv(tiempo_meses, estatus) ~ edad_emision + fumador + genero + producto")
modelo_completo <- coxph(variables_completas, data = data, ties = "efron", x=TRUE, y=TRUE)

summary(modelo_completo)

# Paso 1: Pruebas unitarias
vars <- setdiff(names(data), c("tiempo_meses", "estatus"))
vars

m_paso1<- lapply(vars, function(v) {
  f <- as.formula(paste("Surv(tiempo_meses, estatus) ~ ", v))
  coxph(f, data = data)
})
names(m_paso1) <- vars

# Detemrinar cuales son significativas
summ_uni <- lapply(m_paso1, summary)
p_valores_uni <- do.call(rbind, lapply(names(summ_uni), function(v) {
  coeficientes <- summ_uni[[v]]$coefficients

  data.frame(
    variable = v,
    termino = rownames(coeficientes),
    p_valor = coeficientes[, "Pr(>|z|)"],
    row.names = NULL
  )
}))

p_valores_uni$significativa <- p_valores_uni$p_valor < 0.05
p_valores_uni[order(p_valores_uni$p_valor), ]

signif_por_variable <- tapply(
  p_valores_uni$p_valor < 0.05,
  p_valores_uni$variable,
  any
)

# Variables significativas de manera individual
vars_sig <- names(signif_por_variable[signif_por_variable])
vars_sig
# Variables no significativas de manera individual
vars_no_sig <- names(signif_por_variable[!signif_por_variable])
vars_no_sig

# Paso 2: Modelo con las variables significativas
formula_paso2 <- reformulate(
  vars_sig,
  response = "Surv(tiempo_meses, estatus)"
)

m_paso2 <- coxph(
  formula_paso2,
  data = data,
  ties = "efron",
  x = TRUE,
  y = TRUE
)
summary(m_paso2)

# como todas las variables son significativas, no se eliminan más variables y se obtiene el modelo final igual al paso 2.
modelo_final <- formula_paso2
vars_final <- vars_sig

modelo_final <- coxph(
  modelo_final,
  data = data,
  ties = "efron",
  x = TRUE,
  y = TRUE
)

#modelo final
summary(modelo_final)

drop1(modelo_final, test= "Chisq")

#----------------------------------------------
# 3. Validación de supuestos del modelo de Cox
#---------------------------------------------- 

# prueba de hipotesis para riesgos proporcionales 
zph <- cox.zph(modelo_final, transform = "km")
print(zph)

#residuales de Schoenfeld
zph <- cox.zph(modelo_final, transform = "km")
titulos_zph <- c(
  "Edad de emisión (p = 0.40)",
  "Condición de fumador (p = 0.37)",
  "Género (p = 0.11)",
  "Tipo de producto (p = 0.28)"
)

par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.8, 1.2), oma = c(0, 0, 2.5, 0), family = "sans")

for (i in 1:4) {
  plot(
    zph[i],
    col      = uady_navy,
    lwd      = 2,
    pch      = 16,
    cex      = 0.45,
    bty      = "l",
    las      = 1,
    xlab     = "Tiempo de vida (meses)",
    ylab     = expression(hat(beta)(t)),
    main     = titulos_zph[i],
    col.main = uady_navy,
    col.lab  = uady_text,
    col.axis = uady_text,
    cex.main = 1.05,
    cex.lab  = 0.95,
    cex.axis = 0.85
  )
  abline(h = 0, col = uady_gold, lty = 2, lwd = 1.6)
}

mtext(
  "Residuales escalados de Schoenfeld (Prueba global: p = 0.25)",
  outer = TRUE, cex = 1.15, font = 2, col = uady_navy
)
par(mfrow = c(1, 1))


# Bondad de ajuste: Residuales de cox-snell

y_fit     <- modelo_final$y
event_fit <- as.integer(y_fit[, 2])
mart      <- as.numeric(residuals(modelo_final, type = "martingale"))
cox_snell <- pmax(event_fit - mart, 0)
cs_fit    <- survfit(Surv(cox_snell, event_fit) ~ 1)

par(mar = c(4.5, 4.5, 3, 1.5), family = "sans")

plot(
  cs_fit,
  fun      = "cumhaz",
  col      = uady_navy,
  lwd      = 2.2,
  bty      = "l",
  las      = 1,
  xlab     = expression("Residual de Cox-Snell (" * r[Ci] * ")"),
  ylab     = expression("Riesgo acumulado estimado " * hat(H)(r[C])),
  main     = "Bondad de ajuste global: residuales de Cox-Snell",
  col.main = uady_navy,
  col.lab  = uady_text,
  col.axis = uady_text,
  cex.main = 1.15,
  cex.lab  = 1.0,
  cex.axis = 0.9
)
grid(col = uady_grid, lty = 1)
abline(a = 0, b = 1, col = uady_alert, lty = 2, lwd = 2.2)

legend(
  "topleft",
  legend   = c("Riesgo acumulado empírico (IC 95%)", "Recta teórica Exp(1): y = x"),
  col      = c(uady_navy, uady_alert),
  lty      = c(1, 2),
  lwd      = c(2.2, 2.2),
  bty      = "n",
  cex      = 0.9,
  text.col = uady_text
)

#residuales de devianza y martingala
dev <- residuals(modelo_final, type = "deviance")
mar <- residuals(modelo_final, type = "martingale")

par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1.2), family = "sans")

# Panel izquierdo: Devianza
plot(
  dev,
  pch      = 19,
  cex      = 0.6,
  col      = adjustcolor(uady_navy, alpha.f = 0.55),
  bty      = "l",
  las      = 1,
  xlab     = "Índice de observación",
  ylab     = "Residual de devianza",
  main     = "Residuales de devianza",
  col.main = uady_navy,
  col.lab  = uady_text,
  col.axis = uady_text,
  cex.main = 1.1,
  cex.lab  = 0.95,
  cex.axis = 0.85
)
abline(h = 0, col = uady_slate, lty = 3, lwd = 1.4)
abline(h = c(-2, 2), col = uady_alert, lty = 2, lwd = 1.8)
sum(abs(dev) > 2)
range(dfbs)

# Panel derecho: Martingala
plot(
  mar,
  pch      = 19,
  cex      = 0.6,
  col      = adjustcolor(uady_gold, alpha.f = 0.65),
  bty      = "l",
  las      = 1,
  xlab     = "Índice de observación",
  ylab     = "Residual de martingala",
  main     = "Residuales de martingala",
  col.main = uady_navy,
  col.lab  = uady_text,
  col.axis = uady_text,
  cex.main = 1.1,
  cex.lab  = 0.95,
  cex.axis = 0.85
)
abline(h = 0, col = uady_navy, lty = 3, lwd = 1.4)

par(mfrow = c(1, 1))

#Dianostico de influencia: DFBETA Y DFBETAS
dfb  <- residuals(modelo_final, type = "dfbeta")
dfbs <- residuals(modelo_final, type = "dfbetas")

# Colores agrupados por covariable (4 Edad, 2 Fumador, 1 Género, 3 Producto)
col_grupos <- c(
  rep(uady_navy, 4),
  rep(uady_gold, 2),
  uady_slate,
  rep(uady_alert, 3)
)

# 2 paneles arriba + 1 franja inferior compartida para la leyenda
layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(0.86, 0.14))
par(mar = c(4.2, 4.5, 2.8, 1.2), family = "sans")

# Panel izquierdo: DFBETA
matplot(
  dfb,
  type     = "h",
  lty      = 1,
  col      = col_grupos,
  bty      = "l",
  las      = 1,
  xlab     = "Observación",
  ylab     = "DFBETA",
  main     = "Influencia en escala original (DFBETA)",
  col.main = uady_navy,
  col.lab  = uady_text,
  col.axis = uady_text,
  cex.main = 1.05,
  cex.lab  = 0.95,
  cex.axis = 0.85
)
abline(h = 0, col = uady_text, lty = 2)

# Panel derecho: DFBETAS
matplot(
  dfbs,
  type     = "h",
  lty      = 1,
  col      = col_grupos,
  bty      = "l",
  las      = 1,
  xlab     = "Observación",
  ylab     = "DFBETAS",
  main     = "Influencia estandarizada (DFBETAS)",
  col.main = uady_navy,
  col.lab  = uady_text,
  col.axis = uady_text,
  cex.main = 1.05,
  cex.lab  = 0.95,
  cex.axis = 0.85
)
abline(h = 0, col = uady_text, lty = 2)

# Franja inferior: Leyenda única centrada (sin recortes ni traslapes)
par(mar = c(0, 0, 0, 0))
plot.new()
legend(
  "center",
  legend   = c("Edad de emisión", "Fumador", "Género", "Producto"),
  col      = c(uady_navy, uady_gold, uady_slate, uady_alert),
  lty      = 1,
  lwd      = 2.5,
  horiz    = TRUE,
  bty      = "n",
  cex      = 0.95,
  text.col = uady_text
)

layout(1)

# ========================================================
# 4. Interpretación del modelo: Comparación de subpoblaciones
# ========================================================

# Definir las dos subpoblaciones (con los mismos niveles de factor que 'data')
perfiles <- data.frame(
  edad_emision = factor(c("60-65", "71-75"), levels = levels(data$edad_emision)),
  fumador      = factor(c("No fumador", "Fumador"), levels = levels(data$fumador)),
  genero       = factor(c("Femenino", "Masculino"), levels = levels(data$genero)),
  producto     = factor(c("Vida entera", "Vida universal"), levels = levels(data$producto))
)
rownames(perfiles) <- c("Perfil A (Bajo riesgo)", "Perfil B (Alto riesgo)")
print(perfiles)

# Comparación en términos de función de riesgo (Hazard Ratio con IC 95%)
# Matriz de diseño sin intercepto para ambos perfiles
X_perf <- model.matrix(delete.response(terms(modelo_final)), data = perfiles)[, -1, drop = FALSE]
diff_X <- X_perf[2, ] - X_perf[1, ] # Contraste: Perfil B vs Perfil A

log_hr <- sum(diff_X * coef(modelo_final))
se_log_hr <- sqrt(as.numeric(t(diff_X) %*% vcov(modelo_final) %*% diff_X))

hr_B_vs_A <- exp(log_hr)
ic_hr     <- exp(log_hr + c(-1, 1) * qnorm(0.975) * se_log_hr)

cat("\n--- Comparación de Riesgo (Perfil B vs Perfil A) ---\n")
cat(sprintf("Log(HR) = %.4f (EE = %.4f)\n", log_hr, se_log_hr))
cat(sprintf("HR = %.4f | IC 95%%: [%.4f, %.4f]\n", hr_B_vs_A, ic_hr[1], ic_hr[2]))

# Comparación en términos de funciones de supervivencia y probabilidades
surv_perfiles <- survfit(modelo_final, newdata = perfiles)

# Medianas de supervivencia estimadas
cat("\n--- Medianas de supervivencia (meses) ---\n")
print(surv_perfiles)

# Probabilidades de supervivencia estimadas en tiempos clave (6, 12, 24 y 36 meses)
tiempos_clave <- c(6, 12, 24, 36)
res_prob <- summary(surv_perfiles, times = tiempos_clave)

tabla_prob <- data.frame(
  Meses      = res_prob$time,
  S_Perfil_A = round(res_prob$surv[, 1], 4),
  IC_A_inf   = round(res_prob$lower[, 1], 4),
  IC_A_sup   = round(res_prob$upper[, 1], 4),
  S_Perfil_B = round(res_prob$surv[, 2], 4),
  IC_B_inf   = round(res_prob$lower[, 2], 4),
  IC_B_sup   = round(res_prob$upper[, 2], 4)
)
cat("\n--- Probabilidades de supervivencia estimadas S(t|Z) ---\n")
print(tabla_prob, row.names = FALSE)

# Gráfica comparativa de funciones de supervivencia
perfiles <- data.frame(
  edad_emision = factor(c("60-65", "71-75"), levels = levels(data$edad_emision)),
  fumador      = factor(c("No fumador", "Fumador"), levels = levels(data$fumador)),
  genero       = factor(c("Femenino", "Masculino"), levels = levels(data$genero)),
  producto     = factor(c("Vida entera", "Vida universal"), levels = levels(data$producto))
)
surv_perfiles <- survfit(modelo_final, newdata = perfiles)

par(mar = c(4.5, 4.5, 3, 1.5), family = "sans")

plot(
  surv_perfiles,
  col      = c(uady_navy, uady_gold),
  lwd      = 2.3,
  conf.int = TRUE,   # Al omitir lty, R dibuja curvas sólidas e IC 95% punteados
  bty      = "l",
  las      = 1,
  ylim     = c(0, 1.02),
  xlab     = "Tiempo de vida (meses)",
  ylab     = expression("Probabilidad de supervivencia estimada " * hat(S)(t ~ "|" ~ Z)),
  main     = "Supervivencia estimada por el modelo de Cox: Perfiles A vs. B",
  col.main = uady_navy,
  col.lab  = uady_text,
  col.axis = uady_text,
  cex.main = 1.1,
  cex.lab  = 1.0,
  cex.axis = 0.9
)
grid(nx = NA, ny = NULL, col = uady_grid, lty = 1)

legend(
  "topright",
  legend   = c(
    "Perfil A: Mujer, 60-65, No fumador, Vida entera",
    "Perfil B: Hombre, 71-75, Fumador, Vida universal",
    "Bandas de confianza al 95%"
  ),
  col      = c(uady_navy, uady_gold, uady_text),
  lty      = c(1, 1, 2),
  lwd      = c(2.3, 2.3, 1.3),
  bty      = "n",
  cex      = 0.85,
  text.col = uady_text
)

