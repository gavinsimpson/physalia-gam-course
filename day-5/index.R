# Generated from
# day-5/index.qmd
# Run from the course root: source("day-5/index.R", chdir = TRUE)
# Keep the complete course bundle together so data and assets resolve.

## ----setup, include=FALSE, cache=FALSE----------------------------------------
source(here::here("scripts", "plot-setup.R"))
options(htmltools.dir.version = FALSE)
knitr::opts_chunk$set(cache = TRUE, dev = "svglite", echo = TRUE, message = FALSE,
                      warning = FALSE,
                      fig.height = 6, fig.width = 1.777777 * 6)

library("gridGraphics")
library("here")
library("mgcv")
library("qgam")
library("gratia")
library("ggplot2")
library("forcats")
library("purrr")
library("mvnfast")
library("tibble")
library("patchwork")
library("tidyr")
library("knitr")
library("viridis")
library("readr")
library("dplyr")
library("sf")
library("gglm")

## plot defaults
theme_set(theme_bw(base_size = 16, base_family = "Fira Sans"))



## ----correlated-data-eg, fig.show = "hide"------------------------------------
set.seed(321)
n <- 100
time <- 1:n
xt <- time/n
Y <- (1280 * xt^4) * (1- xt)^4
y <- as.numeric(Y + arima.sim(list(ar = 0.3713),
                              n = n))
df <- tibble(y = y, time = time, f = Y)

# plot
plt <- ggplot(df, aes(x = time, y = y)) +
  geom_point() +
  geom_line(aes(y = f),
            col = "steelblue", lwd = 2)
plt




## ----fit-correlated-data-eg, fig.show = "hide"--------------------------------
# standard fit
m_reml <- gam(y ~ s(time, k = 20), data = df,
              method = "REML")
# use GCV
m_gcv <- gam(y ~ s(time, k = 20), data = df)

# fitted values
fv_reml <- fitted_values(m_reml)
fv_gcv <- fitted_values(m_gcv)

# plot
plt + geom_line(data = fv_reml,
               aes(x = time, y = .fitted),
               col = "red") +
  geom_line(data = fv_gcv,
            aes(x = time, y = .fitted),
            col = "darkgreen")




## ----fit-correlated-data-gamm, fig.show = "hide"------------------------------
# standard fit
m_ar1 <- gamm(y ~ s(time, k = 20), data = df,
              correlation = corAR1(form = ~ 1), #<--
              method = "REML")

# fitted values
fv_ar1 <- fitted_values(m_ar1$gam)

# plot
gamm_plt <- plt +
  geom_ribbon(data = fv_ar1,
    aes(ymin = .lower_ci, ymax = .upper_ci,
      y = NULL),
    alpha = 0.2, fill = "hotpink") +
  geom_line(data = fv_ar1,
    aes(x = time, y = .fitted),
    col = "hotpink", lwd = 1.5)
gamm_plt




## ----fit-correlated-data-bam-0------------------------------------------------
m <- bam(y ~ s(time, k = 10), data = df, method = "fREML")


## ----bam-acf------------------------------------------------------------------
#| fig-align: center
acf(resid(m))


## ----bam-pacf-----------------------------------------------------------------
#| fig-align: center
pacf(resid(m))


## ----fit-correlated-data-bam-1, fig.show = "hide"-----------------------------
# standard fit
b_ar1 <- bam(
  y ~ s(time, k = 20), data = df,
  rho = 0.35, #<--
  method = "fREML"
)



## ----fit-correlated-data-bam-plot, fig.show = "hide"--------------------------
# fitted values
fv_bar1 <- fitted_values(b_ar1)

# plot
bar1_plt <- plt +
  geom_ribbon(data = fv_bar1,
    aes(ymin = .lower_ci, ymax = .upper_ci,
      y = NULL),
    alpha = 0.2, fill = "hotpink") +
  geom_line(data = fv_bar1,
    aes(x = time, y = .fitted),
    col = "hotpink", lwd = 1.5)
bar1_plt




## ----autocorrel-compare-fits-plots, echo = FALSE------------------------------
#| fig-align: center
(gamm_plt + ggtitle("GAMM")) + (bar1_plt + ggtitle("BAM"))


## -----------------------------------------------------------------------------
model_edf(m_ar1, b_ar1)

## GAMM AR(1) rho
nlme::intervals(m_ar1$lme, which = "var-cov")$corStruct


## ----danger-will-robinson, echo = FALSE---------------------------------------
#| fig-align: center
knitr::include_graphics("resources/dangerwillrobinson-1.png")


## ----setup-nei----------------------------------------------------------------
nei <- list()
start <- pmax(1, (1:100) - 5)
end <- pmin(100, (0:99) + 5)
nt <- lapply(1:100, \(x) start[x]:end[x])
nei$a <- unlist(nt)
nei$ma <- cumsum(lapply(nt, length))
nei$d <- nei$a
nei$md <- nei$ma


## ----ncv-vis-nei--------------------------------------------------------------
#| fig-align: center
mgcvUtils::vis_nei(nei)


## ----ncv-fitted-plot, fig.show = "hide"---------------------------------------
m_ncv <- gam(y ~ s(time, k = 20),
  data = df, method = "NCV",
  nei = nei)

fv_ncv <- fitted_values(m_ncv)
ncv_plt <- plt +
  geom_ribbon(data = fv_ncv,
    aes(ymin = .lower_ci, ymax = .upper_ci,
      y = NULL),
    alpha = 0.2, fill = "hotpink") +
  geom_line(data = fv_ncv,
    aes(x = time, y = .fitted),
    col = "hotpink", lwd = 1.5)
ncv_plt




## ----compare-all-methods, echo = FALSE, fig.height = 4, out.width = "98%"-----
#| fig-align: center
(gamm_plt + ggtitle("GAMM")) +
  (bar1_plt + ggtitle("BAM")) +
  (ncv_plt + ggtitle("NCV")) + plot_layout(ncol = 3, nrow = 1)


## ----pint-sim-data, echo = FALSE----------------------------------------------
#| fig-align: center
df <- data_sim("gwf2", n = 400, scale = 1, dist = "normal", seed = 8)
df |>
  ggplot(aes(x = x, y = y)) +
  geom_point() +
  geom_function(fun = gw_f2, colour = "#0072B2", linewidth = 1.5)


## ----pint-fit-model-----------------------------------------------------------
m <- gam(y ~ s(x), data = df, method = "REML", family = gaussian())


## ----pint-fitted-model, echo = FALSE------------------------------------------
#| fig-align: center
m |> conditional_values(condition = "x", unconditional = TRUE) |>
  draw() + geom_point(data = df, aes(x = x, y = y))


## ----pint-fitted-model-with-fs, echo = FALSE----------------------------------
#| fig-align: center
ds <- data_slice(m, x = evenly(x, n = 200)) |>
  mutate(.row = row_number())
fs <- fitted_samples(m, n_draws = 50, quantity = "expectation", data = ds,
  seed = 24, unconditional = TRUE) |>
  left_join(ds)
m |> conditional_values(condition = "x", unconditional = TRUE) |>
  draw() + geom_point(data = df, aes(x = x, y = y)) +
  geom_line(data = fs, aes(x = x, y = .fitted, group = .draw), alpha = 0.3, colour = "#0072B2")


## ----pint-sampling-uncertainty, echo = FALSE----------------------------------
#| fig-align: center
library("distributional")
library("ggdist")
mu <- predict(m, newdata = data.frame(x = 0.5))
sigma <- m$scale
df |>
  ggplot(aes(x = x, y = y)) +
  stat_halfeye(aes(ydist = dist_normal(mean = mu, sd = sigma)),
    x = 0.5, scale = 0.2, slab_fill = "#E69F00", slab_alpha = 0.7
  ) +
  geom_point() +
  geom_function(fun = gw_f2, colour = "#0072B2", linewidth = 1.5) +
  geom_point(x = 0.5, y = mu, colour = "red")


## ----pint-prediction-data-----------------------------------------------------
ds <- data_slice(m, x = evenly(x, n = 200)) |>
  mutate(.row = row_number())
fv <- fitted_values(m, data = ds)


## ----pint-posterior-samples---------------------------------------------------
ps <- posterior_samples(m, n_draws = 10000, data = ds, seed = 24,
  unconditional = TRUE) |>
  left_join(ds, by = join_by(.row == .row))
ps


## ----setup-pint---------------------------------------------------------------
quantile_fun <- function(x, probs = c(0.025, 0.5, 0.975), ...) {
  tibble::tibble(
    .value = quantile(x, probs = probs, ...),
    .q = probs * 100
  )
}

library("tidyr")
p_int <- ps |>
  group_by(.row) |>
  reframe(quantile_fun(.response)) |>
  pivot_wider(
    id_cols = .row, names_from = .q, values_from = .value,
    names_prefix = ".q"
  ) |>
  left_join(ds, by = join_by(.row == .row))


## ----print-pint---------------------------------------------------------------
p_int


## ----pint-example-plot, fig.show = "hide"-------------------------------------
fv |>
  ggplot(aes(x = x, y = .fitted)) +
  # summarise the posterior samples
  geom_hex(
    data = ps, aes(x = x, y = .response, fill = after_stat(count)),
    bins = 50, alpha = 0.7
  ) +
  # add the lower and upper prediction intervals
  geom_line(data = p_int, aes(y = .q2.5), colour = "#56B4E9",
    linewidth = 1.5) +
  geom_line(data = p_int, aes(y = .q97.5), colour = "#56B4E9",
    linewidth = 1.5) +
  # add the lower and upper credible intervals
  geom_line(aes(y = .lower_ci), colour = "#56B4E9", linewidth = 1) +
  geom_line(aes(y = .upper_ci), colour = "#56B4E9", linewidth = 1) +
  # add the fitted model
  geom_line() +
  # add the observed data
  geom_point(data = df, aes(x = x, y = y)) +
  scale_fill_viridis_c(option = "plasma") +
  labs(y = "Response", fill = "n")




## ----ga-fail-setup, echo = FALSE----------------------------------------------
#| fig-align: center
ga_fail <- function(seed) {
  df <- tibble(y = c(
    rep(0, 89), 1, 0, 1, 0, 0, 1, rep(0, 13), 1, 0, 0, 1,
    rep(0, 10), 1, 0, 0, 1, 1, 0, 1, rep(0, 4), 1, rep(0, 3),
    1, rep(0, 3), 1, rep(0, 10), 1, rep(0, 4), 1, 0, 1, 0, 0,
    rep(1, 4), 0, rep(1, 5), rep(0, 4), 1, 1, rep(0, 46)
  )) |>
    mutate(
      x = withr::with_seed(
        seed,
        sort(c(0:10 * 5, rnorm(length(y) - 11) * 20 + 100))
      ),
      .row = row_number()
    ) |>
    relocate(.row, .before = 1L)
  df
}
df <- ga_fail(3)

df |>
  ggplot(aes(x = x, y = y)) +
  geom_point()


## ----ga-fail-model------------------------------------------------------------
m_logit <- gam(
  y ~ s(x, k = 15),
  data = df,
  method = "REML",
  family = binomial(link = "logit")
)


## ----ga-fail-plot-ga-int, fig.show = "hide"-----------------------------------
# posterior draws using Gaussian approx
fs_ga <- fitted_samples(m_logit, n_draws = 2000, quantity = "expectation",
  seed = 2)
# ignore these columns when summarising
excl_col <- c(".draw", ".parameter", ".row")

# compute the Gaussian approx credible interval
int_ga <- fs_ga |>
  group_by(.row) |>
  median_qi(
    .width = c(0.5, 0.8, 0.95),
    .exclude = excl_col
  ) |>
  left_join(df, by = join_by(.row == .row))

# plot this
plt_ga <- df |>
  ggplot(aes(x = x, y = y)) +
  geom_point() +
  geom_lineribbon( # uses ggdist
    data = int_ga,
    aes(x = x, y = .fitted, ymin = .lower, ymax = .upper)
  ) +
  scale_fill_brewer() +
  labs(title = "Gaussian approximation")
plt_ga




## -----------------------------------------------------------------------------
fs_mh <- fitted_samples(m_logit,
  n_draws = 2000, quantity = "expectation", seed = 2, method = "mh",
  thin = 2, rw_scale = 0.4
)


## ----ga-fail-plot-mh-int, fig.show = "hide"-----------------------------------
# compute the MH credible interval
int_mh <- fs_mh |>
  group_by(.row) |>
  median_qi(
    .width = c(0.5, 0.8, 0.95),
    .exclude = excl_col
  ) |>
  left_join(df, by = join_by(.row == .row))

# plot this
plt_mh <- df |>
  ggplot(aes(x = x, y = y)) +
  geom_point() +
  geom_lineribbon(
    data = int_mh,
    aes(x = x, y = .fitted, ymin = .lower, ymax = .upper)
  ) +
  scale_fill_brewer() +
  labs(title = "Metropolis Hasting sampler")
plt_mh




## ----gaussian-distributions-plt, echo = FALSE---------------------------------
#| fig-align: center
x <- seq(8, -8, length = 500)
df <- data.frame(density = c(dnorm(x, 0, 1), dnorm(x, 0, 2), dnorm(x, 2, 1), dnorm(x, -2, 1)),
                 x = rep(x, 4),
                 distribution = factor(rep(c("mean = 0; var = 1", "mean = 0; var = 4",
                                             "mean = 2; var = 1", "mean = -2; var = 1"), each = 500),
                                       levels = c("mean = 0; var = 1", "mean = 0; var = 4",
                                                  "mean = 2; var = 1", "mean = -2; var = 1")))
plt1 <- ggplot(subset(df, distribution %in% c("mean = 0; var = 1", "mean = 0; var = 4")),
               aes(x = x, y = density, colour = distribution)) +
    geom_line(size = 1) + theme(legend.position = "top") +
    guides(col = guide_legend(title = "Distribution", nrow = 2, title.position = "left")) +
    labs(x = "x", y = "Probability density")

plt2 <- ggplot(subset(df, distribution %in% c("mean = 2; var = 1", "mean = -2; var = 1")),
               aes(x = x, y = density, colour = distribution)) +
    geom_line(size = 1) + theme(legend.position = "top") +
    guides(col = guide_legend(title = "Distribution", nrow = 2, title.position = "left")) +
    labs(x = "x", y = "Probability density")

plt <- plt1 + plt2
plt


## ----eval = FALSE-------------------------------------------------------------
# gam(list(accel ~ s(times, k = 20, bs = "ad"),
#                ~ s(times, k = 10)),
#          data = mcycle,
#          method = "REML", # <== IIRC REML is only option for these LSS
#          family = gaulss())


## ----psamples-setup-----------------------------------------------------------
data(mcycle, package = "MASS")
mcycle <- mcycle |>
  mutate(
    .row = row_number() # adding a row number for later joining
  ) |>
  relocate(.row, .before = 1L)

# fit the standard GAM
m_gau <- gam(accel ~ s(times, k = 20),
  data = mcycle, method = "REML"
)


## ----psamples-gau-gam---------------------------------------------------------
n_sim <- 10                           # how many samples per data point?
n_data <- nrow(mcycle)                # how many data?

# simulate new data
sim_gau <- predicted_samples(m_gau, n_draws = n_sim, seed = 10) |>
  left_join(mcycle |> select(-accel), # join on the observed data for times
    by = ".row"
  ) |>
  rename(accel = .response) |>        # rename
  bind_rows(mcycle |>
    relocate(.after = last_col())) |> # bind on observed data
  mutate(                             # add indicator: simulated or observed
    type = rep(c("simulated", "observed"),
      times = c(n_sim * n_data, n_data)
    ),
    .alpha = rep(                     # set alpha values for sims & observed
      c(0.2, 1), time = c(n_sim * n_data, n_data)
    )
  )


## ----psamples-plot-gau-gam, fig.show = "hide"---------------------------------
library("ggokabeito"); library("patchwork")
plt_labs <- labs(
  x = "Time after impact [ms]",
  y = "Acceleration [g]"
)

plt_gau <- sim_gau |>
  ggplot(aes(x = times)) +
  geom_point(aes(y = accel, colour = type, alpha = .alpha)) +
  plt_labs +
  scale_colour_okabe_ito(order = c(6, 5)) +
  scale_alpha_identity()
plt_gau




## ----psamples-gaulss-gam------------------------------------------------------
m_gaulss <- gam(
  list(
    accel ~ s(times, k = 20, bs = "tp"), # linear predictor for mu
    ~ s(times, bs = "tp")                # linear predictor for sd
  ),
  data = mcycle,
  family = gaulss()
)


## ----psamples-gaulss-gam-predicted-samples------------------------------------
sim_gaulss <- predicted_samples(m_gaulss, n_draws = n_sim, seed = 20) |>
  left_join(mcycle |> select(-accel),    # join on the observed data for times
    by = ".row"
  ) |>
  rename(accel = .response) |>           # rename
  bind_rows(mcycle |>
    relocate(.after = last_col())) |>    # bind on observed data
  mutate( # add indicator: simulated or observed
    type = rep(c("simulated", "observed"),
      times = c(n_sim * n_data, n_data)
    ),                                   # set alpha values for sims & observed
    .alpha = rep(c(0.2, 1), time = c(n_sim * n_data, n_data))
  )


## ----psamples-plot-both, fig.width = 1.777777 * 7-----------------------------
#| fig-align: center
plt_gaulss <- plt_gau %+% sim_gaulss # replaces the data

plt_gau + ggtitle("Mean-only GAM") +
  plt_gaulss + ggtitle("Distributional GAM") +
  plot_layout(guides = "collect", ncol = 2)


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


## -----------------------------------------------------------------------------
#| fig-align: center
gglm(model_slider)


## -----------------------------------------------------------------------------
#| fig-align: center
gglm(model_switch)


## ----glm-penguins, cache = TRUE-----------------------------------------------
glm_slider <- glm(body_mass_g ~ flipper_length_mm, data = penguins, family = Gamma("log"))
glm_switch <- glm(body_mass_g ~ species, data = penguins, family = Gamma("log"))


## -----------------------------------------------------------------------------
#| fig-align: center
gglm(glm_slider)


## -----------------------------------------------------------------------------
#| fig-align: center
gglm(glm_switch)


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
(df_diet1 <- datagrid(model = m_cw, diet = "1", grid_type = "counterfactual"))


## -----------------------------------------------------------------------------
(df_diet2 <- datagrid(model = m_cw, diet = "2", grid_type = "counterfactual"))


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

