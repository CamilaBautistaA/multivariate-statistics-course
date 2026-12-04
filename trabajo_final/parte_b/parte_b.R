###############################################################################
## TÉCNICAS MULTIVARIADAS - TRABAJO FINAL - PARTE (b)
## Comparación de dos vectores de ubicación: mujeres vs. hombres
## Datos: SIGU-UNALM, Población Académica (reportes.lamolina.edu.pe)
##        10 semestres (2021-II a 2026-I), 12 especialidades
## Unidad de análisis: especialidad-semestre (120 pares mujer/hombre)
## Vector de desempeño: (tasa de retiro %, % situación irregular, edad media)
###############################################################################

## 0. Paquetes ----------------------------------------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(vegan)       # PERMANOVA (adonis2), como en Permanova.R del curso
library(mvnormtest)  # mshapiro.test, como en 1.Manova_Mancova.R
library(energy)      # prueba de normalidad multivariada energy (mvnorm.etest)

set.seed(2026)

## 1. Datos -------------------------------------------------------------------
## Opción A (por defecto): leer el CSV entregado con el trabajo.
## Opción B: volver a descargar desde la API pública del SIGU
##           (las cifras pueden cambiar porque es un sistema vivo;
##            el CSV entregado tiene fecha de corte 06/12/2026).

descargar_sigu <- function() {
  library(jsonlite)
  base <- "https://reportes.lamolina.edu.pe/api/reportes/poblacion-academica/alumnos-matriculados/"
  ciclos <- fromJSON(paste0(base, "ciclos"))
  irreg  <- c("Observado", "Separado", "Suspendido", "Prueba", "Separado por trika")
  out <- lapply(ciclos$codigo, function(cc) {
    p    <- fromJSON(paste0(base, "poblacion?ciclo=", cc))
    filas <- p$matricula$filas[, c("idCarrera", "facultad", "especialidad")]
    g    <- p$grupos
    g$edad_num <- suppressWarnings(as.numeric(sub(" .*", "", g$edad)))  # "35 años a más" -> 35
    g %>%
      group_by(idCarrera, sexo) %>%
      summarise(n           = sum(total),
                retirados   = sum(total[estado != "MAT"]),
                irregulares = sum(total[situacion %in% irreg]),
                n_edad      = sum(total[!is.na(edad_num)]),
                suma_edad   = sum((edad_num * total)[!is.na(edad_num)]),
                .groups = "drop") %>%
      left_join(filas, by = "idCarrera") %>%
      mutate(ciclo = as.integer(cc),
             semestre = ciclos$descripcion[ciclos$codigo == cc]) %>%
      rename(id_carrera = idCarrera)
  })
  bind_rows(out) %>%
    select(ciclo, semestre, id_carrera, facultad, especialidad, sexo,
           n, retirados, irregulares, n_edad, suma_edad) %>%
    arrange(ciclo, id_carrera, sexo)
}

# datos <- descargar_sigu(); write.csv(datos, "datos_parte_b.csv", row.names = FALSE)
datos <- read.csv("datos_parte_b.csv", fileEncoding = "UTF-8")

## 2. Indicadores por especialidad-semestre-sexo --------------------------------
datos <- datos %>%
  mutate(tasa_retiro   = 100 * retirados / n,
         pct_irregular = 100 * irregulares / n,
         edad_media    = suma_edad / n_edad,
         par           = paste(ciclo, id_carrera, sep = "_"),
         sexo          = factor(sexo, levels = c("F", "M"),
                                labels = c("Mujeres", "Hombres")))

vars <- c("tasa_retiro", "pct_irregular", "edad_media")

## 3. Descriptivos ------------------------------------------------------------
desc <- datos %>%
  group_by(sexo) %>%
  summarise(across(all_of(vars), list(media = mean, de = sd)), n = n())
print(desc)

## Formato ancho: un par (mujeres, hombres) por especialidad-semestre
ancho <- datos %>%
  select(par, ciclo, especialidad, sexo, all_of(vars)) %>%
  pivot_wider(names_from = sexo, values_from = all_of(vars))

X_muj <- as.matrix(ancho[, paste0(vars, "_Mujeres")])
X_hom <- as.matrix(ancho[, paste0(vars, "_Hombres")])
D     <- X_muj - X_hom                     # diferencias mujeres - hombres
colnames(D) <- vars
n <- nrow(D); p <- ncol(D)
cat("Pares:", n, " Variables:", p, "\n")
print(round(colMeans(D), 3))

## Gráfico: distribución de las diferencias
ggplot(pivot_longer(as.data.frame(D), everything()),
       aes(x = name, y = value)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_boxplot(fill = "#9ecae1") +
  facet_wrap(~ name, scales = "free") +
  labs(x = NULL, y = "Diferencia (mujeres - hombres)") +
  theme_minimal()
ggsave("fig_b1_diferencias.png", width = 8, height = 3.5, dpi = 150)

## 4. Supuesto de normalidad multivariada de las diferencias ---------------------
print(mshapiro.test(t(D)))                       # Shapiro-Wilk multivariado
print(mvnorm.etest(D, R = 999))                  # prueba energy (Székely-Rizzo)

## 5. PRUEBA PARAMÉTRICA: T² de Hotelling para muestras pareadas -----------------
## H0: mu_D = 0  (mismo vector de medias para mujeres y hombres)
dbar <- colMeans(D)
S_D  <- cov(D)
T2   <- n * t(dbar) %*% solve(S_D) %*% dbar
Fc   <- (n - p) / (p * (n - 1)) * T2
pF   <- pf(Fc, p, n - p, lower.tail = FALSE)
cat(sprintf("T2 = %.3f  F(%d, %d) = %.3f  p = %.3g\n", T2, p, n - p, Fc, pF))

## Equivalente con paquetes del curso (si están instalados):
if (requireNamespace("ICSNP", quietly = TRUE)) print(ICSNP::HotellingsT2(D))
## MVTests::Mpaired(T1 = X_muj, T2 = X_hom) da el mismo resultado.

## Intervalos simultáneos de Bonferroni al 95 % para cada diferencia
tcrit <- qt(1 - 0.05 / (2 * p), n - 1)
ic <- data.frame(variable = vars, dif_media = dbar,
                 li = dbar - tcrit * sqrt(diag(S_D) / n),
                 ls = dbar + tcrit * sqrt(diag(S_D) / n))
print(ic, digits = 3)

## Pruebas t pareadas univariadas (seguimiento)
print(sapply(vars, function(v) t.test(D[, v])$p.value))

## 6. PRUEBAS NO PARAMÉTRICAS ---------------------------------------------------
## 6.1 PERMANOVA (adonis2) con permutaciones restringidas dentro de cada par:
##     solo se intercambia la etiqueta de sexo dentro de la misma
##     especialidad-semestre, respetando el diseño pareado.
Y  <- scale(datos[, vars])                       # variables estandarizadas
dY <- dist(Y, method = "euclidean")
perm <- how(nperm = 9999, blocks = datos$par)
permanova <- adonis2(dY ~ sexo, data = datos, permutations = perm)
print(permanova)

## Homogeneidad de dispersiones (supuesto de PERMANOVA)
print(permutest(betadisper(dY, datos$sexo), permutations = 999))

## 6.2 Prueba de aleatorización por cambio de signo sobre T²
##     (bajo H0 cada diferencia es simétrica en torno a 0)
B <- 9999
T2_perm <- replicate(B, {
  s  <- sample(c(-1, 1), n, replace = TRUE)
  Ds <- D * s
  db <- colMeans(Ds)
  n * t(db) %*% solve(cov(Ds)) %*% db
})
p_perm <- (sum(T2_perm >= c(T2)) + 1) / (B + 1)
cat(sprintf("T2 observado = %.3f   p (aleatorización) = %.4f\n", T2, p_perm))

## 6.3 Prueba de Wilcoxon de rangos con signo por variable (seguimiento)
print(sapply(vars, function(v) wilcox.test(D[, v], exact = FALSE)$p.value))
