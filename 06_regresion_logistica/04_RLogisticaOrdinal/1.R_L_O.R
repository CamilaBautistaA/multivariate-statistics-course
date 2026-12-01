

#######################################################
###            Regresión Logística Ordinal          ###
### Profesor: Clodomiro Fernando Miranda Villagómez ###
#######################################################

library(tinytable)
library(haven)
library(forcats)
library(MASS)
library(effectsize)
library(brant)
library(VGAM)
library(ggeffects)
library(DescTools)
library(performance)
library(DHARMa)
library(cardx)
library(tidyverse)
library(sjPlot)
library(gtsummary)
library(readxl)
theme_set(ggeffects::theme_ggeffects())

######################################
#####           PARTE 1           ####
######################################


# Regresión Ordinal demistificada = Proportional Odds = 
# Ordered Logit = Cumulative Link

# Ordinal Regression = 
# Proportional Odds Model =
# Ordered Logit Model =
# Cumulative Link Model

## Tres Objetivos
# 1. Razones por la que la funciòn summary es horrible para explicar el modelo 
# ordinal. 
# 2. Resolveremos todas las limitaciones
# 3. Extraeremos el màximo conocimiento de los modelos ordinales

# Veremos còmo obtener las probabilidades reales para cada resultado posible
# Còmo entender las diferencias de riesgo (RD = risk differences) y la razòn de
# riesgos (RR = risk ratios) que es una opciòn màs amigable que la razòn de 
# odds (OR = odds ratio) que confunde a mucha gente.
# Còmo interpretar las probabilidades acumulativas, por ejemplo, cuàl es la
# probabilidad de tener un nivel de salud mental de moderada o menos.
# Còmo encontrar las probabilidades de excedencia, es decir, la probabilidad de 
# tener un nivel de salud mental por encima de cierto nivel.

# Obtener datos.
# Se estudiaràn los factores que afectan la salud mental. Analizaremos los 
# niveles de salud mental con la variable dependiente salud_mental con 4 niveles: 
# discapacitado, moderado, leve y bueno. La variable salud_mental se debe 
# definir como un factor ordenado (Ord.factor).
# Las categorìas tienen un orden natural pero las brechas entre ellas no son 
# iguales ni mensurables. Es por esto que a la regresiòn ordinal se le llama 
# modelo logit ordenado. Ejemplos: Escalas de licor: totalmente en desacuerdo, 
# en desacuerdo, neutral, de acuerdo y totalmente de acuerdo. Calificaciones de 
# gravedad, por ejemplo, leve, moderado y severa.
# En nuestro ejemplo las categorìas son: 1. discapacitado, 2. moderado, 
# 3. leve, 4. buena.
# Las variables predictoras son 1. estrato social (ses) con categorìas bajo y 
# alto y 2. eventos trascendentes durante la vida (eventos) es una variable 
# cuantitativa.

data <- read_excel("data_ordinal.xlsx")

tt(head(data, 20))
str(data)
dim(data)
data = data[, -1]

data$salud_mental = as.ordered(data$salud_mental)
data$ses = as.factor(data$ses)
str(data)

summary(data)

# La salud_mental va de menor (si la persona està discapacitada) a mayor 
# (la persona està bien)
data$salud_mental = fct_relevel(data$salud_mental,
                                    c('discapacitado', 'moderado', 'leve', 'bien'))

contrasts(data$salud_mental)

data$ses = fct_relevel(data$ses, c('bajo', 'alto'))

contrasts(data$ses)

head(data)

view_df(data, show.frq=T, show.prc = T, show.na = T)

data %>% 
  plot_frq(salud_mental)

data %>% 
  group_by(salud_mental) %>%
  plot_frq(ses) %>%
  plot_grid()

tbl_summary(data,
            by=salud_mental,
            statistic = all_continuous() ~ '{mean} ({sd})') %>%
  add_p() %>%
  add_ci()

tbl_summary(data,
            by=salud_mental)

# se aprecia que la salud mental es independiente del ses y
# en cada nivel de salud mental la proporción de de ses altos y bajos es similar.
library(ggstatsplot)
ggbarstats(
  data = data,
  x = ses,
  y = salud_mental,
  label = 'both') +
  theme(legend.position = 'top')

# Correr el modelo de RL Ordinal

model <- polr(salud_mental ~ ses + eventos, data=data,Hess=TRUE)
summary(model)

library(brant)
# Ejecute la prueba de Brant en el modelo
brant(model) # Prueba omnibus no y cada predicor NS, se prefiere usar la 
# R.L Ordinal en lugar de la R.L Multinomial u otro método multivariado.
gofcat::brant.test(model)

# Mètodo gràfico. Se grafican las medias de los predictores por nivel de 
# categorìa en una lìnea continua y los valores esperados asumiendo que las
# suposiciones de odds proporcionales son verdaderas en una lìnea discontinua.
# Si las lìneas continua y discontinua siguen una estrecha correlaciòn, el 
# supuesto de odds proporcionales de nuestro modelo es sòlido, pero si empiezan 
# a distanciarse el mètodo gràfico es mejor que la prueba de Brandt porque 
# muestra en què medida el supuesto es erròneo. Si el supuesto se viola 
# gravemente se puede usar como alternativa el modelo logìstico multinomial.
rms::plot.xmean.ordinaly(salud_mental ~ ses + eventos, data=data)

# Ver el R Markdown

# Utilizaremos la funciòn 'Cumulative Link Models' (clm) del paquete {ordinal}.
# 'Modelo de enlace acumulativo´'
library(ordinal)
m = clm(salud_mental ~ ses + eventos, data=data)

# H0: B1 = B2 = ... = Bk = 0
m0 = vglm(salud_mental ~ 1, data = data, family = cumulative(link = 'logitlink', parallel = TRUE))
m1 = vglm(salud_mental ~ ses + eventos, data = data, family = cumulative(link = 'logitlink', parallel = TRUE))
lrtest(m0, m1) # se concluye que al menos un beta es diferente de cero

PseudoR2(model, 'all')

library(generalhoslem)
lipsitz.test(m) # El modelo se ajusta bien a los datos

# Efecto Marginal Promedio
library(erer)
efecto_marginal = ocME(model)
# Si una persona es de ses alta la probabilidad de ser discapacitado disminuye
# en 0.176 y este efecto no es significativo.
# Si una persona es de ses alta la probabilidad de estar bien aumenta en 0.208
# y este efecto no es significativo.
# por cada evento adicional la probabilidad de ser discapacitado aumenta en 0.049.
# Este efecto es significativo
# por cada evento adicional la probabilidad de pertenecer a la categorìa leve 
# disminuye en 0.014. Este efecto no es significativo 
efecto_marginal
efecto_marginal$out # verificar si el efecto es significativo

summary(m)

# para las predicciones considerar los signos de los coeficientes de esta salida
summary(m1) 

# PREDICCIÔN
# Para una persona de ses = baja y que ha tenido 1 evento se le predice que 
# tendrà salud mental leve (categorìa 3)
summary(data)
b11 = -2.2094; b12 = -1.2128; b13 = 0.2819; b2 = -1.1112; b3 = 0.3189
link1 = b11 + b2*0 + b3*1
pi1 = exp(link1)/(1+exp(link1))
(prob1 =pi1)            # probabilidad de discapacitado

link2 = b12 + b2*0 + b3*1
pi2 = exp(link2)/(1+exp(link2))
(prob2 = pi2 - prob1)   # probabililidad de moderado

link3 = b13 + b2*0 + b3*1
pi3 = exp(link3)/(1+exp(link3))
(prob3 = pi3 - prob1 - prob2) # probabilidad de leve

(prob4 = 1-prob1 - prob2 - prob3) # probabilidad de bien

# De otra forma
# Con m se obtienen las probabilidades
predict(m, newdata = data.frame(ses = 'bajo', eventos = 1, type = 'response'))

# Con m1 se obtienen los logit y con model la clase
predict(m1, newdata = data.frame(ses = 'bajo', eventos = 1, type = 'response'))
predict(model, newdata = data.frame(ses = 'bajo', eventos = 1))

library(ggeffects)
ggeffect(m)
ggeffect(m) |> plot() %>% plot_grid()

model_performance(m)

# la funciòn summary da informaciòn incompleta

summary(m)

# Con una persona de ses alto la "posibilidad" de tener una mejor salud mental
# aumenta en 1.1 (positivo). Cuando los eventos aumentan en uno la "posibilidad"
# de tener una mejor salud mental disminuye en 0.32 (-0.32 negativo) o aumenta 
# la "posibilidad" de caer en una categoría inferior de salud mental
rl_table = tbl_regression(model)
rl_table

library(ggstats)
ggcoef_table(model)
ggcoef_model(m1)

# -2.2094, -1.2128 y 0.2819 son los interceptos de cada ecuación
rl_table1 = tbl_regression(model, intercept = T)
rl_table1

ggcoef_table(model, intercept = TRUE)
ggcoef_model(model, intercept = TRUE)

# Para una persona de ses alto es 3.04 más ventajoso ("probable", "propenso") 
# que esté en una categoría superior de salud mental.
# Cuando los eventos aumentan en uno es 0.73 menos ventajoso ("probable", "propenso")
# que una que una persona esté en una categoría superior de salud mental.
rl_table2 = tbl_regression(model, exponentiate = T)
rl_table2
interpret_oddsratio(c(3.04, 0.73))
?interpret_oddsratio

plot_model(model)
plot_model(model, show.intercept = T, show.values = T, width=0.1)+
  ylab('ODDS RATIO')

ggcoef_table(model, intercept = FALSE, exponentiate = TRUE)
ggcoef_table(model, intercept = TRUE, exponentiate = TRUE)
ggcoef_model(model, intercept = FALSE, exponentiate = TRUE)
ggcoef_model(model, intercept = TRUE, exponentiate = TRUE)

# Cuando el nivel socioeconòmico es alto y no bajo, el ratio 
# de observar una salud mental de mayor nivel comparado con salud mental de menor 
# nivel se incrementa en 204% (OR = 3.04) manteniendo constantes las otras variables. Esto 
# indica que si una persona es de nivel socioeconòmico alto la probabilidad de 
# que presente un mayor nivel de salud mental aumenta, aunque la prueba es no
# significativa (H0: OR = 1)
# Al incrementarse en uno el nùmero de eventos trascendentes el ratio 
# de observar una salud mental de mayor nivel comparado con salud mental de menor 
# nivel se reduce en 27% (OR = 0.73) manteniendo constantes las otras variables. Esto indica
# que cuando aumenta el nùmero de eventos trascendentes la probabilidad de que las 
# personas presenten mayor nivel de salud mental disminuye. Esta prueba es 
# significativa (H0: OR = 1)

exp(-0.32) 
exp(1.1) 


tab_model(m,
          show.reflvl = T,
          show.intercept = F,
          p.style = 'numeric_stars')

windows()
check_model(model)
dev.off()

check_predictions(model)
check_collinearity(model)
plot(check_collinearity(model))

#A continuacion un abs(z value) > 2 indica que el coeficiente es significativo con
#un nivel de significacion de 5%.
# Si el valor abs(z) esta por encima de 2 es estadisticamente 
#significativo al nivel del 5%.
summary(m)
coefs <- coef(model)
coefs
# Como los VIF<5 no existe problemas de multicolinealidad entre las variables
# independientes.
print(car::vif(model))

exp(coefs)

#####################################
# MISCELÄNEA con el paquete emmeans #
#####################################

# mejor usar la funciòn emmeans, donde se muestra las dos categorìas de ses
library(emmeans)
emmeans(m, revpairwise ~ ses) # 1.11 es el log(OR) = log(odds1/odds2) =
# log(odds1)-log(odds2) = log(palta/(1-palta))-log(pbaja/(1-pbaja)) = 1.11 
# = 0.795 - (-0.316)
# Significa que el ses alto (en comparación con el ses bajo) aumenta el 
# log(odds) con una salud mental más alta en 1.11

# la fuciòn summary sòlo muestra los coeficientes de umbral de ses = alta 
# como estimate. Estos coeficientes, estàn en unidades de log(odds) y son las
# intersecciones para la categorìa llamada no especificada en el modelo ordinal 
# (la funciòn emmeans muestra que esa categorìa es alta).

# cut = moderado|leve indica menor o igual a moderado (complemento mayor que moderado)
emmeans(m, ~ cut | ses, mode = 'linear.predictor') # los valores están en 
# unidades de log(odds).

# La función summary sólo da la mitad de la información (sin decir que mitad) y
# no proporciona resultados interpretables como probabilidades para 
# las categorías de respuesta o incluso odds ratios, es necesario hacer cálculos
# manuales para obtener información útil. Por ejemplo, calcular 
# exp(1.1112) = odds ratio = 3.04
exp(1.1112) # exp(log(OR)) = OR. Es 3.04 màs ventajoso tener salud mental 
# màs alta con ses alto.

# Con ses = baja hay tres puntos de corte que se obtienen cuando los predictores
# son ceros: -0.846, 0.150 y 1.645. Si se exponencian los puntos de corte se 
# obtienen valores en escala de odds acumuladas.
exp(-0.846) # Las odds acumuladas de estar en la categoría "discapacitado" 
# (frente a estar en una categoría superior) son 0.429. 
# La P(Y <= discapacitado) = 0.429/(1+0.429) = 0.3
0.429/(1+0.429)

exp(0.15) # Las odds acumuladas de estar en "discapacitado o moderado" frente a
# "leve o bien" son 1.162.
# La P(Y <= moderado) = 1.162/(1+1.1629) = 0.537
1.162/(1+1.1629)

exp(1.645) # Las odds acumuladas de estar en "discapacitado, moderado o leve" 
# frente a "bien" son 5.181. 
# La P(Y <= leve) = 5.181/(1+5.181) = 0.838
5.181/(1+5.181)

# Estas probabilidades acumuladas de una persona de ses = baja implican 
# probabilidades de categoría cuando los predictores toman el valor de cero:
  
# Discapacitado: 0.300
# Moderado: 0.537−0.300=0.237
# Leve: 0.838−0.537=0.301
# Bien: 1−0.838=0.162

# También se puede hallar las odds acumuladas y la probabilidades de cada 
# categoría de salud mental de acuerdo al ses y con valores determinados de 
# eventos.
emmeans(m, ~ cut | ses | eventos, mode = 'linear.predictor', CIs = TRUE, infer = TRUE,
        at = list(eventos = c(2, 7)))

library(sjPlot)
tab_model(m)

# Càlculo de probabilidades predichas bàsicas de la salud mental (salud_mental
# hace las veces de variable predictora sintètica).
# 1. Càlculo de las probabilidades bàsicas de los ses para cada nivel de salud 
# mental.
# Con una salud mental moderada hay una probabilidad de ser de ses bajo de 0.237
# y alta de 0.153
basic_probs = m %>%
  emmeans(specs = ~ salud_mental | ses, mode = 'prob')
basic_probs

# Una persona que ha tenido 7 eventos y es discapacitado tiene una probabilidad 
# de 0.5057 de ser de ses baja
basic_probs1 = m %>%
  emmeans(specs = ~ salud_mental | ses | eventos, mode = 'prob', CIs = TRUE, infer = TRUE,
          at = list(eventos = c(2, 7)))
basic_probs1

# Visualizar las probabilidades bàsicas de los salud_mental para cada nivel de ses.
# Hay intervalos que se superponen lo cual indica que no hay diferencias 
# significativas. 

basic_probs_plot = emmip(m, salud_mental ~ ses, mode = 'prob',
                         dodge = 0.3, CIs = TRUE) +
  theme(legend.position = 'top') +
  scale_y_continuous(labels = scales::percent, limits = c(-0.1, 1)) +
  ylab('Probabilidades Predichas Bàsicas')

basic_probs_plot


basic_probs_plot1 = emmip(m, salud_mental ~ ses | eventos, mode = 'prob',
                          dodge = 0.3, CIs = TRUE, at = list(eventos = c(0, 9))) +
  theme(legend.position = 'top') +
  scale_y_continuous(labels = scales::percent, limits = c(-0.1, 1)) +
  ylab('Probabilidades Predichas Bàsicas')

basic_probs_plot1

# Para determinar si las probabilidades de de ser de ses alto versus bajo 
# se puede hacer de dos maneras (con el RD o con el RR)
# RD = Absolute Risk Difference = Diferencia de riesgo absoluto
# RR = Risk Ratio o Relative Risk = razòn de riesgo o riesgo relativo

# Càlculo de la: Absolute Risk Difference (RD) = Probability 1 - Probability 2
# Obtener risk differences o diferencia de riesgos de los ses en cada 
# nivel de estado de salud. Por ejemplo, en salud_mental = moderada: la probabilidad
# de que una persona sea de ses bajo excede a la probabilidad
# de que una persona de ses alto en 0.0843.

basic_probs %>% pairs()

# Ejemplo: Usando RD con ses = baja 
# La probabilidad de tener salud mental moderada es 6.34% menor que leve, pero
# esta diferenciA es estadìsticamente no significativa. Lo cual
# es màs fàcil de interpretar que la relaciòn de riesgo (RR).
0.237-0.301

# Obtener RD entre los niveles de salud mental, en cada ses.
# Probabilidades bàsicas. Por ejemplo, con ses = baja, en discapacitado - leve
# estimate = -0.000481 (0.300-0.301) significa que la probabilidad de que un 
# una persona de ses bajo tenga una salud mental de discapacitado es menor en 
# 0.000481 que la probabilidad de que que tenga salud mental de leve.

# RD
m %>%
  emmeans(specs = ~ salud_mental | ses, mode = 'prob') %>%
  pairs()

m %>%
  emmeans(specs = ~ salud_mental | ses | eventos, mode = 'prob', 
          at = list(eventos = 6)) %>% pairs()


# Obtener los RR (Risk Ratios o Relative Risk o Razòn de Riesgo) de salud mental 
# en cada ses
basic_probs %>%
  emmeans::regrid('log') %>%
  emmeans::contrast(method = 'pairwise') %>%
  summary(type = 'response', infer = TRUE, by = NULL)

basic_probs1 %>%
  emmeans::regrid('log') %>%
  emmeans::contrast(method = 'pairwise') %>%
  summary(type = 'response', infer = TRUE, by = NULL)

# Ver las probabilidades bàsicas anteriores. RR de baja (discapacitado/bien)
# 0.300/0.162 → la probabilidad de ser discapacitado es 
# 1.856 veces o 85.6% mayor que la probabilidad de leve, y es 
# estadìsticamente no significativo

# La funciòn emmeans no proporciona directamente los odds ratios para modelos
# ordinales. Hay que calcularlos manualmente

# Obtener odds ratios (OR) de los ses, en salud_mental = bien, manualmente
odds1bajo = (0.162/(1-0.162))
odds1alto = (0.370/(1-0.370))

OR1 = odds1bajo/odds1alto
OR1

# Obtener odds ratios (OR) de los ses, en salud_mental = leve, manualmente
odds2bajo = (0.301/(1-0.301))
odds2alto = (0.354/(1-0.354))

OR2 = odds2bajo/odds2alto
OR2

# Obtener odds ratios (OR) y RR de los ses, en cada nivel de salud mental,
# automaticamente
basic_probs

basic_probs %>%
  as_tibble() %>%
  dplyr::select(- SE, -df) %>%
  pivot_wider(id_cols = salud_mental,
              names_from = ses, values_from = prob) %>%
  mutate(Odds_bajo = bajo / (1-bajo),
         Odds_alto = alto / (1-alto)) %>%
  mutate(RR = bajo / alto,
         OR = Odds_bajo / Odds_alto) %>%
  mutate_if(is.numeric, ~ round(., 2))

# Prueba de hipótesis ordinaria H0: Pi = 0.42 
(emm2 = emmeans(m, specs = ~ salud_mental | ses, mode = 'prob'))
test(emm2, null = 0.42)
summary(emm2, null = 0.42, infer = c(TRUE, TRUE))
test(emm2, null = 0.42, side = 'left')

# Prueba de hipótesis ordinaria H0: Pi-Pj = 0.14 
# Creando una cuadrícula de referencia
rg.emm = regrid(emm2)
(pares = pairs(rg.emm)) # Prueba de hipótesis ordinaria H0: Pi-Pj = 0 
(pares1 = pairs(rg.emm, null = 0.14))
(pares2 = pairs(rg.emm, null = 0.14, side = 'great'))

# Pruebas de equivalencia para cada una de las 4 probabilidades
# Probar que las 4 probabilidades son equivalentes a 0.4 con una tolerancia de 
# ± 0.10 (es decir H0: Pi<=0.3 o Pi>=0.5  vs  H1: 0.3<Pi<0.5)
# H1 indica que la probabilidad es equivalente a 0.4

test(emm2, null = 0.4, delta = 0.10, side = 'equivalence')

# Pruebas de equivalencia para las diferencias de probabilidades por pares.
# Supongamos que una diferencia inferior a 0.4 es irrelevante
# es decir H0: abs(Pi-Pj) >= 0.4   vs  H1: abs(Pi-Pj) < 0.4
# H1 indica equivalencia

test(pares, delta = 0.4, side = 'equivalence', adjust = 'bonferroni')

######################################
#####           PARTE 2           ####
######################################

## Regresión ordinal parte 2: probabilidades acumuladas y de excedencia

# Por ejemplo, la probabilidad acumulada de salud_mental moderada, es la 
# probabilidad de tener una salud mental menor o igual que moderada o la 
# probabilidad de tener salud_mental moderada o discapacitada. Es como preguntar
# cuál es la probabilidad de una moderada moderada o menor.
# La probabilidad de excedencia representa la posibilidad de tener una 
# salud_mental por encima de nivel. Una probabilidad de excedencia de salud_mental
# moderada significa la probabilidad de tener una salud mental de leve o buena.
# Es la probabilidad de tener una salud_mental mayor que moderada.

#############################################
##    Probabilidades Acumuladas         #####
#############################################

# 2. Obtener probabilidades Acumuladas de los cut (cortes) en los ses. 
# Por ejemplo, en ses = baja, la probabilidad menor o igual que moderado / leve  
# es menor que leve|bien en 0.301.

library(emmeans)
library(multcomp)
cum_probs = m %>%
  emmeans(specs = ~ cut | ses, mode = 'cum.prob')

cld(cum_probs)

cum_probs1 = m %>%
  emmeans(specs = ~ cut | eventos | ses, mode = 'cum.prob', at = list(eventos = 6))

cld(cum_probs1)

# Visualizar las probabilidades acumuladas
# cut actúa como un predictor sintético aunque no figura en el modelo m.

cum_probs_plot = emmip(m, cut ~ ses, mode = 'cum.prob',
                       dodge = 0.3, CIs = TRUE) +
  theme(legend.position = 'top') +
  scale_y_continuous(labels = scales::percent) +
  ylab('Probabilidades Acumuladas')

cum_probs_plot

cum_probs_plot1 = emmip(m, cut ~ eventos | ses, mode = 'cum.prob',
                        dodge = 0.3, CIs = TRUE, at = list(eventos = c(1, 4, 8))) +
  theme(legend.position = 'top') +
  scale_y_continuous(labels = scales::percent) +
  ylab('Probabilidades Acumuladas')

cum_probs_plot1

# Obtener RD = Risk Differences. Por ejemplo, en ses = baja, las 3 diferencias 
# de probabilidades acumuladas son negativas

cum_probs %>% pairs()

# Obtener RD = Risk Differences. Por ejemplo, con 6 eventos y ses = baja, las
# tres diferencias de probabilidades son negativas.

cum_probs1 %>% pairs()

# Otra manera de hallar las diferencias ya halladas con: cum_probs %>% pairs()

m %>%
  emmeans(specs = ~ cut | ses, mode = 'cum.prob' )

m %>%
  emmeans(specs = ~ cut | ses, mode = 'cum.prob' ) %>%
  pairs(infer = TRUE) %>%
  as_tibble() %>%
  dplyr::select(-SE, -df, -z.ratio) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

# Obtener RR = Risk Ratios = Razón de Riesgo. Por ejemplo, con ses = baja los RR 
# de las probabilidades acumuladas son menores que 1.

cum_probs %>%
  regrid('log') %>%
  emmeans::contrast(method = 'pairwise') %>%
  summary(type = 'response', infer = TRUE, by = NULL) %>%
  dplyr::select(-SE, -df, -z.ratio) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

# Simplificando el anàlisis (eligiendo un punto de corte particular)

emmeans(m, pairwise ~ cut,
        mode = 'cum.prob', at = list(ses = 'alto'))

emmeans(m, pairwise ~ cut,
        mode = 'cum.prob', at = list(eventos = 5))

# Prueba de hipótesis ordinaria H0: Pi = 0.42 
(emm2 = emmeans(m, specs = ~ cut | ses, mode = 'cum.prob'))
test(emm2, null = 0.42)
summary(emm2, null = 0.42, infer = c(TRUE, TRUE))
test(emm2, null = 0.42, side = 'left')

# Prueba de hipótesis ordinaria H0: Pi-Pj = -0.14 
# Creando una cuadrícula de referencia
rg.emm = regrid(emm2)
(pares = pairs(rg.emm)) # Prueba de hipótesis ordinaria H0: Pi-Pj = 0 
(pares1 = pairs(rg.emm, null = -0.14))
(pares2 = pairs(rg.emm, null = -0.14, side = 'great'))

# Pruebas de equivalencia para cada una de las 3 probabilidades de corte.
# Probar que las 3 probabilidades son equivalentes a 0.12 con una tolerancia de 
# ± 0.11 (es decir H0: Pi<=0.01 o Pi>=0.23  vs  H1: 0.01<Pi<0.23)
# H1 indica que la probabilidad es equivalente a 0.12

test(emm2, null = 0.12, delta = 0.11, side = 'equivalence')

# Pruebas de equivalencia para las diferencias de probabilidades por pares.
# Supongamos que una diferencia inferior a 0.4 es irrelevante
# es decir H0: abs(Pi-Pj) >= 0.4   vs  H1: abs(Pi-Pj) < 0.4
# H1 indica equivalencia

test(pares, delta = 0.4, side = 'equivalence', adjust = 'bonferroni')

#############################################
##    Probabilidades de Excedencia      #####
#############################################

# La probabilidad acumulada y la probabilidad de excedencia son complementarias.
# La probabilidad de excedencia es la probabilidad de que un nivel de salud_mental
# exceda un umbral particular.

# Obtener probabilidades de excedencia. Por ejemplo, en ses = alta hay una
# probabilidad de 0.723 de que se tenga una salud_mental leve o buena.
# Mientras que la probabilidad de ese evento es de 0.462 para ses bajo.

exc_probs = m %>%
  emmeans::emmeans(specs = ~ cut | ses, mode = 'exc.prob')

exc_probs

# Visualizar las probabilidades de excedencia

exc_prob_plot = emmip(m, cut ~ ses, mode = 'exc.prob',
                      dodge = 0.3, CIs = TRUE) +
  theme(legend.position = 'top') +
  scale_y_continuous(labels = scales::percent) +
  ylab('Probabilidades de Excedencia')

exc_prob_plot

library(patchwork)
basic_probs_plot + cum_probs_plot + exc_prob_plot

# RD = Diferencias absolutas entre las categorìa de los predictores.
# Por ejemplo en ses = baja la probabilidad de moderado o más es mayor que la
# probabilidad mayor que leve en 0.237
# o buena.

exc_probs %>%
  pairs(infer = TRUE)

# Otra manera de hallar RD = Diferencias absolutas entre umbrales.

m %>%
  emmeans(specs = ~ cut | ses, mode = 'exc.prob' )

m %>%
  emmeans(specs = ~ cut | ses, mode = 'exc.prob' ) %>%
  pairs(infer = TRUE) %>%
  as_tibble() %>%
  dplyr::select(-SE, -df, -z.ratio) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

# RR = Diferencias relativas entre las probabilidades de excedencia de los cortes.

exc_probs %>%
  regrid('log') %>%
  emmeans::contrast(method = 'pairwise') %>%
  summary(type = 'response', infer = TRUE, by = NULL) %>%
  dplyr::select(-SE, -df, , -null, -z.ratio) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

# Para interpretar RR mayores que 1.
# Por ejemplo, con ses alta: discapacitado|moderado / moderado|leve, laprobabilidad
# de una salud mental mayor que discapacitado es mayor que la probabilidad de una 
# salud mental mayor que moderado en 1.211 (o 21.1% màs), esta diferencia no es 
# estadìsticamente significativa.

exc_probs %>%
  regrid('log') %>%
  emmeans::contrast(method = 'revpairwise') %>%
  summary(type = 'response', infer = TRUE, by = NULL) %>%
  dplyr::select(-SE, -df, , -null, -z.ratio) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

# Prueba de hipótesis ordinaria H0: Pi = 0.42 
(emm2 = emmeans(m, specs = ~ cut | ses, mode = 'exc.prob'))
test(emm2, null = 0.42)
summary(emm2, null = 0.42, infer = c(TRUE, TRUE))
test(emm2, null = 0.42, side = 'left')

# Prueba de hipótesis ordinaria H0: Pi-Pj = 0.14 
# Creando una cuadrícula de referencia
rg.emm = regrid(emm2)
(pares = pairs(rg.emm)) # Prueba de hipótesis ordinaria H0: Pi-Pj = 0 
(pares1 = pairs(rg.emm, null = 0.14))
(pares2 = pairs(rg.emm, null = 0.14, side = 'great'))

# Pruebas de equivalencia para cada una de las 3 probabilidades de corte.
# Probar que las 3 probabilidades son equivalentes a 0.88 con una tolerancia de 
# ± 0.08 (es decir H0: Pi<=0.80 o Pi>=0.96  vs  H1: 0.80<Pi<0.96)
# H1 indica que la probabilidad es equivalente a 0.88

test(emm2, null = 0.88, delta = 0.08, side = 'equivalence')

# Pruebas de equivalencia para las diferencias de probabilidades por pares.
# Supongamos que una diferencia inferior a 0.4 es irrelevante
# es decir H0: abs(Pi-Pj) >= 0.4   vs  H1: abs(Pi-Pj) < 0.4
# H1 indica equivalencia

test(pares, delta = 0.4, side = 'equivalence', adjust = 'bonferroni')

######################################
#####           PARTE 3           ####
######################################

# Regresión ordinal Parte 3: Análisis del impacto del predictor numérico en los 
# resultados ordenados

# NOTA: Cuando se habla de multivariado se refiere múltiples variables respuesta
# mientras que multivariable se refiere a múltiples variables predictoras.

# Capìtulo 1: Introduction

## Interpretar la Trend (pendiente)
summary(m)

## Ahora se hallan los intervalos para el log(odds-ratio) cuyo valor estimado es 
## Estimate = -0.3189. Esto no lo hace la funciòn summary

library(emmeans)
emtrends(m, var = 'eventos', specs = ~ eventos, infer = TRUE)

# Capìtulo 2: Basic Probabilities

## Què contiene el modelo?
## salud_mental tiene 4 categorìas
ref_grid(m, mode = 'prob')

## Visualizando Effects
## A medida que aumenta los eventos trascendentes, las personas tienen mayor
## probabilidad de estar discapacitados. La probabilidad de tener salud_mental
## moderada aumenta un poco, la probabilidad de leve disminuye un poco y la probabilidad
## de estar bien disminuye.
plot_model(m, type = 'emm', terms = 'eventos[all]')

summary(data$eventos)

# Presentando los 4 gráficos anteriores en uno solo

a = emmip(m, salud_mental ~ eventos, mode = 'prob', CIs = TRUE,
          at = list(eventos = seq(0, 9, 1))) +
  theme(legend.position = 'top') +
  scale_y_continuous(labels = scales::percent,
                     limits = c(-0.1, 1)) +
  ylab('Basic predicted probabilities') +
  geom_vline(xintercept = 2.5, linetype = 'dotted') +
  geom_vline(xintercept = 5.5, linetype = 'dotted')

a
str(m)

## Obtener Basic Probs para cada nivel de salud_mental &
## Absolute Risk Differences entre niveles

# Con 4.28 eventos (promedio) la pendiente de la probabilidad de estar bien es
# (-0.0587, pendiente negativa) y es significativa (diferente de cero), la 
# posibilidad de estar bien disminuye. De otro lado la posibilidad de estar 
# discapacitado aumenta (0.0508, pendiente positiva)


emtrends(m,
         var = 'eventos',
         specs = ~ salud_mental | eventos,
         mode = 'prob',
         infer = TRUE)

# Con un 7 eventos la diferencia de pendientes (discapacitado - bien) 
# es significativa
emtrends(m,
         var = 'eventos',
         specs = pairwise ~ salud_mental | eventos,
         mode = 'prob',
         infer = TRUE,
         at = list(eventos = 7))

## Predicciones especìficas en valores clave

# Con 5 eventos la probabilidad de leve es 0.315 y la diferencia de 
# probabilidades (discapacitado - bien) es no significativa
emmeans(m,
        pairwise ~ salud_mental | eventos,
        mode = 'prob', CIs = TRUE,
        infer = TRUE,
        at = list(eventos = c(2, 5, 8)))

# Las personas que estàn bien tienen una probabilidad de tener 8 eventos de 0.104
# y la diferencia de probabilidades (eventos2 - eventos8) es significativa
emmeans(m,
        pairwise ~ eventos | salud_mental,
        mode = 'prob', CIs = TRUE,
        infer = TRUE,
        at = list(eventos = c(2, 5, 8)))

# Capìtulo 3: Cumulative Probabilities

## Qué más hay en el modelo?
# cut tiene 3 niveles: discapacitado|moderado, moderado|leve, leve|bien
ref_grid(m, mode = 'linear')

## Visualizando Cumulative Probabilities
# moderado|leve (color verde). Conforme aumentan los eventos la probabilidad de
# tener moderada o menos aumenta.
# leve|bien (color azul). Conforme aumentan los eventos la probabilidad de tener
# leve o menos aumenta pero esta probabilidad es mayor que la de rojo para un
# valor de eventos determinado.
b = emmip(m, cut ~ eventos, mode = 'cum.prob', CIs = TRUE,
          at = list(eventos = seq(0, 9, 1))) +
  theme(legend.position = 'top') +
  scale_y_continuous(labels = scales::percent,
                     limits = c(-0.1, 1.1)) +
  ylab('Cumulative predicted probabilities') +
  geom_vline(xintercept = 2.5, linetype = 'dotted') +
  geom_vline(xintercept = 5.5, linetype = 'dashed')

b

## Diferencias de pendiente del umbral
# Con 4.28 eventos (promedio) la pendiente de moderado|leve es positiva (0.0716)
# y significativa (diferente de cero). Las diferenciaS de pendientes son no
# significativas.
emtrends(m,
         var = 'eventos',
         specs = pairwise ~ cut | eventos,
         mode = 'cum.prob',
         infer = TRUE)

## Predicciones específicas con probabilidades acumuladas clave
# Con 5 eventos la probabilidad de estar moderado o menos es 0.46
# y la probabilidad de moderado o menos, menos (-), la probabilidad de 
# leve o menos es significativa
emmeans(m,
        pairwise ~ cut | eventos,
        mode = 'cum.prob', CIs = TRUE, infer = TRUE,
        at = list(eventos = c(2, 5, 8)))

# Capìtulo 4: Probabilidades de Excedencia (Exceedance Probabilities)

## Visualizando Exceedance Probabilities
# discapacitado|moderado (color rojo). Conforme aumentan los eventos la
# probabilidad de tener más que discapacitado (o moderado o màs) disminuye.
# leve|bien (color azul). Conforme aumentan los eventos la
# probabilidad de tener más que leve (o bien o más)
# disminuye pero esta probabilidad es menor que la de rojo para un valor de 
# eventos determinado.

c = emmip(m, cut ~ eventos, mode = 'exc.prob', CIs = TRUE,
          at = list(eventos = seq(0, 9, 1))) +
  theme(legend.position = 'top') +
  scale_y_continuous(labels = scales::percent,
                     limits = c(-0.1, 1.1)) +
  ylab('Exceedance predicted probabilities') +
  geom_vline(xintercept = 2.5, linetype = 'dotted') +
  geom_vline(xintercept = 5.5, linetype = 'dashed')

c

library(patchwork)
ord_num = a +b +c
ord_num

ggsave('ord_num.png',
       plot = ord_num,
       device = png,
       dpi = 999,
       width = 11.9,
       height = 4)

## Diferencias de pendiente del umbral
# Con 4.28 eventos (promedio) la pendiente de discapacitado|moderado es 
# negativa (-0.0508) y significativa (diferente de cero).
# Las diferencias de pendientes son no significativas.
mean(data$eventos)

emtrends(m,
         var = 'eventos',
         specs = pairwise ~ cut | eventos,
         mode = 'exc.prob',
         infer = TRUE)

## Predicciones específicas con probabilidades de excedencia clave.
# Con 2 eventos la probabilidad de tener más que moderado 
# (o leve o más) es 0.742 y la probabilidad de leve o más, menos 
# (-), la probabilidad de bien o más es significativa
emmeans(m,
        pairwise ~ cut | eventos,
        mode = 'exc.prob', CIs = TRUE, infer = TRUE,
        at = list(eventos = c(2, 5, 8)))

# importancia de las variables. Criterio de Anova
car::Anova(m) # eventos es màs importante y ses la menos importante

library(randomForest)
rf = randomForest(salud_mental ~ ses + eventos, data=data)

library(vip)
vip(rf)

# Calcular tabla de confusion y error de clasificacion
names(data)
predictdet = predict(model,data)
table(predictdet,data$salud_mental,dnn=c("Predicho","Observado"))
# Tasa de buena clasificacion
mean(as.character(data$salud_mental) == as.character(predictdet))
# Tasa de mala clasificacion
mean(as.character(data$salud_mental) != as.character(predictdet))

cm <- caret::confusionMatrix(predictdet, data$salud_mental)
print(cm)



