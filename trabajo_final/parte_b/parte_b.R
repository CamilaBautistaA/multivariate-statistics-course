###############################################################################
##  TÉCNICAS MULTIVARIADAS - TRABAJO FINAL - PARTE (b)                       ##
##  Inferencias sobre dos vectores de medias: mujeres vs. hombres            ##
##  Datos: SIGU-UNALM, Población Académica (reportes.lamolina.edu.pe)        ##
##         10 semestres (2021-II a 2026-I) x 12 especialidades x 2 sexos     ##
##  Vector: (tasa de retiro %, % situación irregular, edad media)            ##
##  Muestras dependientes: cada especialidad-semestre aporta un par          ##
##  Estilo de clase: 1.Clase_IM.R (Mpaired, HotellingsT2) y                  ##
##                   Permanova.R (adonis2 en DBCA)                           ##
###############################################################################

rm(list = ls())

library(tidyverse)
library(reshape2)
library(rstatix)
library(ggpubr)
library(ggthemes)
library(mvnormtest)
library(energy)
library(MVTests)
library(ICSNP)
library(vegan)

############################################################
##                 1. IMPORTAR LOS DATOS                  ##
############################################################

## Opción B (opcional): volver a descargar desde la API pública del SIGU.
## Las cifras pueden cambiar porque es un sistema vivo; el CSV entregado
## tiene fecha de corte 06/12/2026.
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

## Opción A (por defecto): leer el CSV entregado con el trabajo
datos <- read.csv("datos_parte_b.csv", fileEncoding = "UTF-8") %>%
  mutate(tasa_retiro   = 100 * retirados / n,
         pct_irregular = 100 * irregulares / n,
         edad_media    = suma_edad / n_edad,
         par  = factor(paste(ciclo, id_carrera, sep = "_")),
         sexo = factor(sexo, levels = c("F", "M"), labels = c("Mujeres", "Hombres")))
datos <- datos %>% arrange(sexo, par)
head(datos[, c("semestre", "especialidad", "sexo", "tasa_retiro", "pct_irregular", "edad_media")])
dim(datos)

############################################################
##               2. ANÁLISIS EXPLORATORIO                 ##
############################################################

datos %>% group_by(sexo) %>%
  summarise(across(c(tasa_retiro, pct_irregular, edad_media), mean), n = n())

datos_largo <- melt(datos[, c("sexo", "tasa_retiro", "pct_irregular", "edad_media")], id = "sexo")
ggplot(datos_largo, aes(x = sexo, y = value, fill = sexo)) +
  geom_boxplot() + facet_wrap(~ variable, scales = "free") +
  scale_fill_manual(values = c("#FFD700", "#00BFFF")) +
  labs(x = NULL, y = NULL, title = "Desempeño por sexo (120 especialidades-semestre)") +
  theme_economist() + theme(legend.position = "none")

############################################################
##     3. CASO UNIVARIADO: t PARA MUESTRAS DEPENDIENTES   ##
############################################################
## H0: mu1 - mu2 = 0  vs.  H1: mu1 - mu2 != 0, para cada variable

m1 <- datos %>% filter(sexo == "Mujeres") %>% select(tasa_retiro, pct_irregular, edad_media)
m2 <- datos %>% filter(sexo == "Hombres") %>% select(tasa_retiro, pct_irregular, edad_media)
t.test(m1$tasa_retiro, m2$tasa_retiro, paired = TRUE)
t_test(data = datos, pct_irregular ~ sexo, paired = TRUE)
t_test(data = datos, edad_media ~ sexo, paired = TRUE)

X <- m1 - m2                      # matriz de diferencias (mujeres - hombres)
sapply(X, function(d) shapiro.test(d)$p.value)

# Gráfico de las diferencias (fig_b1_diferencias.png)
ggplot(melt(X, measure.vars = names(X)), aes(x = variable, y = value)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_boxplot(fill = "#9ecae1") +
  facet_wrap(~ variable, scales = "free") +
  labs(x = NULL, y = "Diferencia (mujeres - hombres)") +
  theme_minimal()
ggsave("fig_b1_diferencias.png", width = 8, height = 3.5, dpi = 150)

############################################################
##   4. CASO MULTIVARIADO: T2 DE HOTELLING (DEPENDIENTES) ##
############################################################
## H0: mu1 - mu2 = 0 (vector)  vs.  H1: mu1 - mu2 != 0

# Atípicos: distancia de Mahalanobis
# (equivale a mvn(X, multivariateOutlierMethod = "quan"))
d2 <- mahalanobis(X, colMeans(X), cov(X))
sum(d2 > qchisq(0.975, df = 3))   # 5 pares atípicos de 120; se conservan

# Supuesto de normalidad multivariada de la matriz de diferencias
mshapiro.test(t(X))
mvnorm.etest(X, R = 999)          # Székely-Rizzo (mvnTest = "energy")

## PRUEBA T2 de Hotelling
# Con la libreria MVTests
result <- Mpaired(T1 = m1, T2 = m2)
summary(result)

# Usando la libreria ICSNP
xbar <- colMeans(X)
xbar
HotellingsT2(X)

# Usando la funcion lm
y <- as.matrix(X)
anova(lm(y ~ 1), test = "Hotelling-Lawley")

# T2 = n * Hotelling-Lawley
n <- nrow(X); p <- ncol(X)
T2 <- n * t(xbar) %*% solve(cov(X)) %*% xbar
T2                                # T2 = 584.0, F(3, 117) = 191.4, p < 0.001

# Intervalos simultáneos de Bonferroni al 95 %
tc <- qt(1 - 0.05 / (2 * p), n - 1)
data.frame(dif = xbar, li = xbar - tc * sqrt(diag(cov(X)) / n),
           ls = xbar + tc * sqrt(diag(cov(X)) / n))

############################################################
##       5. ALTERNATIVA NO PARAMÉTRICA: PERMANOVA         ##
############################################################
## DBCA: sexo = tratamiento, especialidad-semestre = bloque

# Matriz de datos multivariados (estandarizados)
response_matrix <- scale(datos[, c("tasa_retiro", "pct_irregular", "edad_media")])
# Calcular la matriz de distancias (Euclidiana)
dist_matrix <- vegdist(response_matrix, method = "euclidean")
# Aplicar PERMANOVA con adonis2
set.seed(123)
permanova_result <- adonis2(dist_matrix ~ sexo + par, by = "terms",
                            data = datos, permutations = 9999)
print(permanova_result)           # pseudo-F = 155.9, p < 0.001, R2(sexo) = 0.152

# Supuesto: homogeneidad de dispersiones multivariadas
permutest(betadisper(dist_matrix, datos$sexo), permutations = 999)

## CONCLUSIÓN: T2 de Hotelling y PERMANOVA coinciden (p < 0.001): los vectores
## de ubicación de mujeres y hombres no son similares. En la misma especialidad
## y semestre, las alumnas tienen 0.87 puntos menos de retiro, 4.35 puntos menos
## de situación irregular y son 0.56 años más jóvenes.
