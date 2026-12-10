# Generated from
# extras/extras.qmd
# Run from the course root: source("extras/extras.R", chdir = TRUE)
# Keep the course folders together so data and assets resolve.

## ----setup, include=FALSE, cache=FALSE----------------------------------------
source(here::here("scripts", "plot-setup.R"))
options(htmltools.dir.version = FALSE)
knitr::opts_chunk$set(cache = TRUE, dev = "svglite", message = FALSE, warning = FALSE,
                      fig.height = 6, fig.width = 1.777777 * 6)

library("mgcv")
library("gratia")
library("dplyr")
library("ggplot2")
library("patchwork")
library("readr")
library("forcats")

theme_set(theme_bw(base_size = 16, base_family = "Fira Sans"))


## ----echo = FALSE-------------------------------------------------------------
#| fig-align: center
knitr::include_graphics("resources/slider-switch-annotated-80.jpg")


## -----------------------------------------------------------------------------
# install.packages("palmerpenguins")
library("palmerpenguins")
library("tidyr")
penguins <- penguins |> drop_na()

model_slider <- lm(body_mass_g ~ flipper_length_mm, data = penguins)
model_switch <- lm(body_mass_g ~ species, data = penguins)


## -----------------------------------------------------------------------------
library("broom")
tidy(model_slider)
tidy(model_switch)


## -----------------------------------------------------------------------------
tidy(model_slider)


## -----------------------------------------------------------------------------
tidy(model_switch)


## ----glm-penguins, cache = TRUE-----------------------------------------------
glm_slider <- glm(body_mass_g ~ flipper_length_mm, data = penguins, family = Gamma("log"))
glm_switch <- glm(body_mass_g ~ species, data = penguins, family = Gamma("log"))


## ----dependson = "glm-penguins"-----------------------------------------------
tidy(glm_slider)


## -----------------------------------------------------------------------------
exp(0.0115)


## ----echo = FALSE-------------------------------------------------------------
#| fig-align: center
knitr::include_graphics("resources/mixer-board-annotated-80.jpg")


## ----cache = TRUE-------------------------------------------------------------
model_mixer <- lm(body_mass_g ~ flipper_length_mm + bill_depth_mm + species + sex,
                  data = penguins)
tidy(model_mixer)


## -----------------------------------------------------------------------------
library("marginaleffects")


## ----chick-load-data----------------------------------------------------------
data(ChickWeight)
cw <- ChickWeight |>
  as_tibble() |>
  janitor::clean_names() |>
  mutate(
    chick = factor(chick, ordered = FALSE)
  )
cw


## ----fit-sz-gam-to-chicks, cache = TRUE---------------------------------------
ctrl <- gam.control(nthreads = 6)
m_cw <- gam(
  weight ~ s(time) +
    s(time, diet, bs = "sz") +
    s(time, chick, bs = "fs", k = 5),
  data = cw, family = tw(), method = "REML", control = ctrl)


## -----------------------------------------------------------------------------
broom::tidy(m_cw)


## -----------------------------------------------------------------------------
cw


## -----------------------------------------------------------------------------
m_cw |> slopes(variable = "diet")


## -----------------------------------------------------------------------------
df_diet1 <- datagrid(
    model = m_cw, diet = "1",
    grid_type = "counterfactual"
)
head(df_diet1)


## -----------------------------------------------------------------------------
df_diet2 <- datagrid(
    model = m_cw, diet = "2",
    grid_type = "counterfactual"
)
head(df_diet2)


## ----predict-diets------------------------------------------------------------
df_diet3 <- datagrid(model = m_cw, diet = "3", grid_type = "counterfactual")
p_diet1 <- fitted_values(m_cw, data = df_diet1)
p_diet2 <- fitted_values(m_cw, data = df_diet2)
p_diet3 <- fitted_values(m_cw, data = df_diet3)



## ----show-p-diet-1------------------------------------------------------------
p_diet2


## ----show-p-diet-2------------------------------------------------------------
p_diet2


## -----------------------------------------------------------------------------
head(p_diet1 |> pull(.fitted) - p_diet2 |> pull(.fitted))


## -----------------------------------------------------------------------------
mean(p_diet1 |> pull(.fitted) - p_diet2 |> pull(.fitted))


## -----------------------------------------------------------------------------
library("marginaleffects")
m_cw |> avg_slopes(variable = "diet")


## -----------------------------------------------------------------------------
m_cw |> avg_comparisons(variables = "diet")


## -----------------------------------------------------------------------------
m_cw |> comparisons(variable = "diet")


## -----------------------------------------------------------------------------
m_cw |> avg_slopes()


## -----------------------------------------------------------------------------
m_cw |> avg_predictions(newdata = "mean", variable = "diet")


## -----------------------------------------------------------------------------
m_cw |> avg_comparisons(newdata = "mean", variable = "diet")


## -----------------------------------------------------------------------------
datagrid(model = m_cw, diet = c("1", "2", "3", "4"))


## -----------------------------------------------------------------------------
m_cw |> avg_comparisons(variables = list(diet = "pairwise"))


## -----------------------------------------------------------------------------
m_cw |> avg_comparisons(variables = list(diet = "pairwise"), by = "time")


## -----------------------------------------------------------------------------
m_cw |> avg_comparisons(variables = list(diet = "pairwise"),
  by = "time") |>
  hypotheses(multcomp = "fdr")


## ----echo = FALSE, out.width = "90%"------------------------------------------
#| fig-align: center
knitr::include_graphics("resources/miller-bayesian-gam-interpretation-fig.svg")


## ----setup-confint-example, fig = TRUE, fig.width = 11, fig.height = 5.5, results = "hide", echo = FALSE----
#| fig-align: center
library("mgcv")
set.seed(0)
## fake some data...
f1 <- function(x) {exp(2 * x)}
f2 <- function(x) {
  0.2*x^11*(10*(1-x))^6+10*(10*x)^3*(1-x)^10
}
f3 <- function(x) {x*0}

n<-200
sig2 <- 12
x0 <- rep(1:4,50)
x1 <- runif(n, 0, 1)
x2 <- runif(n, 0, 1)
x3 <- runif(n, 0, 1)
e <- rnorm(n, 0, sqrt(sig2))
y <- 2*x0 + f1(x1) + f2(x2) + f3(x3) + e
x0 <- factor(x0)

## fit and plot...
b <- gam(y ~ x0 + s(x1) + s(x2) + s(x3))

op <- par(mar = c(4,4,1,1) + 0.1)
layout(matrix(1:9, ncol = 3, byrow = TRUE))
curve(f1)
curve(f2)
curve(f3)
plot(b, shade = TRUE)
plot(b, shade = TRUE, seWithMean = TRUE) ## better coverage intervals
layout(1)
par(op)


## ----draw-coverage-bands-closup, echo = FALSE---------------------------------
#| fig-align: center
f1_fun <- function(x) {
  y <- f1(x)
  y - mean(y)
}
p1 <- draw(b, select = c("s(x1)"), overall_uncertainty = FALSE) +
  labs(title = "s(x1): without uncertainty in constant") +
  geom_function(fun = f1_fun, colour = "red")
p2 <- draw(b, select = c("s(x1)")) +
  labs(title = "s(x1): with uncertainty in constant") +
  geom_function(fun = f1_fun, colour = "red")

p1 + p2 + plot_layout(ncol = 2)


## ----draw-coverage-bands-closup-x3, echo = FALSE------------------------------
#| fig-align: center
f3_fun <- function(x) {
  y <- f3(x)
  y - mean(y)
}
p1 <- draw(b, select = c("s(x3)"), overall_uncertainty = FALSE) +
  labs(title = "s(x3): without uncertainty in constant") +
  geom_function(fun = f3_fun, colour = "red")
p2 <- draw(b, select = c("s(x3)")) +
  labs(title = "s(x3): with uncertainty in constant") +
  geom_function(fun = f3_fun, colour = "red")

p1 + p2 + plot_layout(ncol = 2)


## ----aic-models-setup, echo = FALSE-------------------------------------------
n <- 200
dat <- data_sim("eg1", n = n, scale = .15, dist = "poisson", seed = 3)
set.seed(22)
dat <- dat |> mutate(x4 = runif(n, 0, 1), x5 = runif(n, 0, 1),
                     f4 = rep(0, n), f5 = rep(0, n))   ## spurious


## ----shrinkage-example-summary, results = "hide"------------------------------
m <- gam(y ~ s(x0) + s(x1) + s(x2) + s(x3) +
           s(x4) + s(x5),
         data = dat,
         method = "REML")

summary(m) # ==>




## ----aic-models, dependson="aic-models-setup"---------------------------------
b0 <- gam(y ~ s(x0) + s(x1) + s(x2),
          data = dat, family = poisson, method = "REML")
b1 <- gam(y ~ s(x0) + s(x1) + s(x2) + s(x3) + s(x4) + s(x5),
          data = dat, family = poisson, method = "REML", select = TRUE)
b2 <- gam(y ~ s(x0) + s(x1) + s(x2) + s(x3) + s(x4) + s(x5),
          data = dat, family = poisson, method = "REML")


## ----aic-example, echo = TRUE, dependson = -1---------------------------------
AIC(b0, b1, b2)


## ----aic-chisq, echo = TRUE---------------------------------------------------
pchisq(2, 1, lower.tail = FALSE)


## ----setup-rat-hormone-example, echo = FALSE----------------------------------
rats_url <- here::here("data", "rats.txt")
rats <- read_table(rats_url, col_types = "dddddddddddd-")
# ignore the warning - it"s due to trailing white space at the ends of each
#   row in the file

rats <- rats |>
    mutate(treatment = fct_recode(factor(group, levels = c(1, 2, 3)),
                                  Low = "1",
                                  High = "2",
                                  Control = "3"),
           treatment = fct_relevel(treatment, c("Control", "Low", "High")),
           subject = factor(subject))

plt_labs <- labs(y = "Head height (distance in pixels)",
                 x = "Age in days",
                 colour = "Treatment")

rat_plt <- ggplot(rats, aes(x = time, y = response,
                            group = subject, colour = treatment)) +
    geom_line() +
    facet_wrap(~ treatment, ncol = 3) +
    plt_labs


## ----plot-rat-data, echo = FALSE----------------------------------------------
#| fig-align: center
rat_plt


## ----obs-per-rat, echo = FALSE------------------------------------------------
rats |>
  na.omit() |>
  count(subject) |>
  count(n, name = "n_rats")


## ----rat-diagnostic-fit-------------------------------------------------------
rat_data <- rats |>
  filter(!is.na(response)) |>
  arrange(subject, time)

rat_fit <- nlme::lme(response ~ treatment:transf_time,
                     random = list(subject = nlme::pdDiag(~ transf_time)),
                     data = rat_data, method = "REML")


## ----rat-conditional, fig.width=12, fig.height=3.7, out.width="81%"-----------
#| fig-align: center
residuals_covariate_plot(rat_fit, covariates = "time", by = "treatment",
  data = rat_data, type = "response", conditioning = "conditional", smooth = FALSE) +
  labs(x = "Age (days)", y = "Residual (pixels)", title = NULL, subtitle = NULL) +
  coord_cartesian(ylim = c(-6.5, 6.5))


## ----rat-marginal, fig.width=12, fig.height=3.7, out.width="81%"--------------
#| fig-align: center
residuals_covariate_plot(rat_fit, covariates = "time", by = "treatment",
  data = rat_data, type = "response", conditioning = "marginal", smooth = FALSE) +
  labs(x = "Age (days)", y = "Residual (pixels)", title = NULL, subtitle = NULL) +
  coord_cartesian(ylim = c(-6.5, 6.5))
