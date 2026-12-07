#######################################################
###     Examen Final TM 2026-II - Pregunta 4        ###
###  Regresión Logística Ordinal (odds proporcionales)###
###        con emmeans: pendientes y prob. acumuladas ###
#######################################################

# Datos: Reportes Académicos SIGU-UNALM (https://reportes.lamolina.edu.pe),
# Población académica, alumnos matriculados 2025-II. Una fila por estudiante.
# Respuesta ordinal: situacion = normal < observado < separado
#   (observado incluye "En prueba"; separado incluye "Suspendido" y
#    "Separado por trika").
# Predictores: sexo (F, M), edad (años) y facultad (control).

library(readxl)
library(tidyverse)
library(forcats)
library(MASS)
library(brant)
library(ordinal)
library(DescTools)
library(emmeans)
library(multcomp)

data <- read_excel("datos_p4_ordinal.xlsx")
str(data)
dim(data)

data$situacion = factor(data$situacion,
                        levels = c('normal', 'observado', 'separado'),
                        ordered = TRUE)
data$sexo = fct_relevel(as.factor(data$sexo), c('F', 'M'))
data$facultad = as.factor(data$facultad)
contrasts(data$sexo)
summary(data)

# Descriptivos
table(data$situacion)
round(prop.table(table(data$sexo, data$situacion), 1) * 100, 2)
round(prop.table(table(data$facultad, data$situacion), 1) * 100, 2)
tapply(data$edad, data$situacion, mean)
# Los hombres tienen más observados y separados que las mujeres

# Correr el modelo de RL Ordinal
model <- polr(situacion ~ sexo + edad + facultad, data = data, Hess = TRUE)
summary(model)

# Odds ratios e intervalos
exp(cbind(OR = coef(model), confint.default(model)))
# sexoM: OR = 1.68, los hombres tienen 68% más odds de estar en una
# categoría de mayor riesgo. edad: OR = 1.047 por año.

# Prueba de Brant (supuesto de odds proporcionales)
brant(model) # Si la prueba omnibus y cada predictor son NS, se prefiere
# la R.L. Ordinal en lugar de la R.L. Multinomial.

# Modelo con clm del paquete {ordinal}
m = clm(situacion ~ sexo + edad + facultad, data = data)
summary(m)

# Prueba de efectos nominales (LR) para odds proporcionales
nominal_test(m) # sexo p = 0.077, edad p = 0.794, facultad p = 0.920

# H0: B1 = B2 = ... = Bk = 0
m0 = clm(situacion ~ 1, data = data)
anova(m0, m) # LR = 58.9, p < 0.001

PseudoR2(model, 'all')

# Modelo con interacción sexo x edad
m2 = clm(situacion ~ sexo * edad + facultad, data = data)
anova(m, m2) # p = 0.673, la interacción no es significativa

#############################
# emmeans: PENDIENTES        #
#############################

# Pendiente de edad en la escala logit (log-odds por año)
emtrends(m, var = 'edad', specs = ~ edad, infer = TRUE)

# Pendientes por sexo y su diferencia (modelo con interacción)
emtrends(m2, var = 'edad', specs = pairwise ~ sexo, infer = TRUE)

# Pendiente de edad sobre las probabilidades acumuladas a los 22 años
emtrends(m, var = 'edad', specs = ~ cut | sexo,
         mode = 'cum.prob', at = list(edad = 22), infer = TRUE)

emtrends(m, var = 'edad', specs = pairwise ~ sexo | cut,
         mode = 'cum.prob', at = list(edad = 22), infer = TRUE)

#############################
# emmeans: PROB. ACUMULADAS  #
#############################

# cut: normal|observado = P(normal); observado|separado = 1 - P(separado)
ref_grid(m, mode = 'linear')

cum_probs = m %>%
  emmeans(specs = ~ cut | sexo, mode = 'cum.prob')
cum_probs
cld(cum_probs)

emmeans(m, specs = pairwise ~ sexo | cut, mode = 'cum.prob')

cum_probs1 = m %>%
  emmeans(specs = ~ cut | sexo * edad, mode = 'cum.prob',
          at = list(edad = c(19, 24, 30)))
cum_probs1

emmeans(m, specs = pairwise ~ edad | sexo * cut, mode = 'cum.prob',
        at = list(edad = c(19, 24, 30)), adjust = 'tukey')

cum_fac = emmeans(m, specs = ~ facultad | cut, mode = 'cum.prob')
cld(cum_fac, Letters = letters)

# Visualizar las probabilidades acumuladas
cum_probs_plot = emmip(m, cut ~ edad | sexo, mode = 'cum.prob', CIs = TRUE,
                       at = list(edad = seq(17, 35, 2))) +
  theme(legend.position = 'top') +
  scale_y_continuous(labels = scales::percent) +
  ylab('Probabilidades Acumuladas')
cum_probs_plot

emmip(m, cut ~ sexo, mode = 'cum.prob', dodge = 0.3, CIs = TRUE) +
  theme(legend.position = 'top') +
  scale_y_continuous(labels = scales::percent) +
  ylab('Probabilidades Acumuladas')
