# Generated from
# day-4/index.qmd
# Run from the course root: source("day-4/index.R", chdir = TRUE)
# Keep the course folders together so data and assets resolve.

## ----setup, include=FALSE, cache=FALSE----------------------------------------
source(here::here("scripts", "plot-setup.R"))
options(htmltools.dir.version = FALSE)
knitr::opts_chunk$set(cache = TRUE, dev = "svglite", echo = TRUE, message = FALSE,
                      warning = FALSE,
                      fig.height = 6, fig.width = 1.777777 * 6)

library("gridGraphics")
library("here")
library("mgcv")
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

## plot defaults
theme_set(theme_bw(base_size = 16, base_family = "Fira Sans"))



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


## ----ranefs-------------------------------------------------------------------
m_nlme <- lme(travel ~ 1, data = Rail, ~ 1 | Rail, method = "REML")

m_gam  <- gam(travel ~ s(Rail, bs = "re"), data = Rail, method = "REML")


## -----------------------------------------------------------------------------
head(Rail)


## -----------------------------------------------------------------------------
m_nlme <- lme(travel ~ 1, data = Rail, ~ 1 | Rail, method = "REML")

m_gam  <- gam(travel ~ s(Rail, bs = "re", k = 2), data = Rail, method = "REML")

unlist(c(fixef(m_nlme), ranef(m_nlme)))
coef(m_gam)


## ----variance-comp-nlme-------------------------------------------------------
m_nlme


## ----variance-comp-gam--------------------------------------------------------
variance_comp(m_gam)


## ----re-basis, fig.show = "hide"----------------------------------------------
pm <- penalty(m_gam, select = "s(Rail)")
draw(pm)




## ----out.width = "95%", echo = FALSE------------------------------------------
#| fig-align: center
knitr::include_graphics("resources/lawton-et-al-hgam-locust-paper-fig.svg")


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


## ----load-shrimp--------------------------------------------------------------
shrimp <- read.csv(here("data", "trawl_nl.csv"))


## ----shrimp-richness----------------------------------------------------------
m_rich <- gam(richness ~ s(year),
              family = poisson,
              method = "REML",
              data = shrimp)


## ----richness-violin, fig.height=5, fig.width=5, echo=FALSE-------------------
#| fig-align: center
ggplot(shrimp) +
  geom_violin(aes(x = richness, y = factor(year))) +
    labs(x = "Number of species", y = "Year")


## ----draw-richness-gam, out.width = "90%"-------------------------------------
#| fig-align: center
draw(m_rich)


## ----trawl-centre-year, cache=FALSE-------------------------------------------
trawls <- mutate(shrimp, cyear = year - 2010)


## ----trawl-varying-coefficient, cache=FALSE-----------------------------------
# One annual slope for all depths
m_constant <- gam(richness ~ s(depth) + cyear,
                  data = trawls, family = nb(), method = "REML")

# Annual slope varies smoothly with depth
m_vc <- gam(richness ~ s(depth) + s(depth, by = cyear),
            data = trawls, family = nb(), method = "REML")


## ----trawl-annual-percent-change, cache=FALSE---------------------------------
year_slope <- coef(m_constant)[["cyear"]]
mean_ratio <- exp(year_slope)
annual_pct <- 100 * (mean_ratio - 1)


## ----trawl-year-slopes, cache=FALSE-------------------------------------------
depths <- data.frame(depth = seq(100, 1300, by = 10), cyear = 1)
slopes <- smooth_estimates(m_vc, select = "s(depth):cyear", data = depths) |>
  add_confint()


## ----trawl-year-slope-plot, echo=FALSE, cache=FALSE, fig.width=11.7, fig.height=3.5----
#| fig-align: center
#| fig-alt: "The estimated annual change in mean species richness rises from near zero at 100 m to 1.3% at 500 m and 3.2% at 1300 m. The pointwise interval widens at greater depths."
ggplot(slopes, aes(depth, 100 * expm1(.estimate))) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = 100 * expm1(.lower_ci), ymax = 100 * expm1(.upper_ci)),
              fill = "#025196", alpha = 0.18) +
  geom_line(colour = "#025196", linewidth = 1) +
  geom_point(data = filter(slopes, depth %in% c(100, 500)), size = 3) +
  scale_x_continuous(breaks = seq(100, 1300, by = 200)) +
  labs(x = "Trawl depth (m)", y = "Annual change in\nmean richness (%)")


## ----trawl-depth-time-predictions, cache=FALSE--------------------------------
trend_grid <- expand_grid(depth = c(100, 500, 1000), year = 2005:2014) |>
  mutate(cyear = year - 2010)
trawl_trends <- fitted_values(m_vc, data = trend_grid, scale = "response")


## ----trawl-depth-time-plot, echo=FALSE, cache=FALSE, fig.width=13, fig.height=4.3----
#| fig-align: center
#| fig-alt: "Three panels show fitted mean species richness from 2005 to 2014 on common axes. At 100 m richness stays near 21 species (+0.04% per year), at 500 m it rises from about 22 to 24 (+1.33%), and at 1000 m from about 25 to 31 (+2.57%). Shaded bands are pointwise 95% intervals for the mean."
depth_labels <- slopes |>
  filter(depth %in% trend_grid$depth) |>
  mutate(label = sprintf("%g m\ng(d) = %.4f  (%+.2f%%/yr)",
                         depth, .estimate, 100 * expm1(.estimate))) |>
  pull(label, name = depth)

ggplot(trawl_trends, aes(year, .fitted)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci),
              fill = "#025196", alpha = 0.18) +
  geom_line(colour = "#025196", linewidth = 1) +
  facet_wrap(vars(depth), nrow = 1, labeller = labeller(depth = depth_labels)) +
  scale_x_continuous(breaks = c(2005, 2010, 2014)) +
  labs(x = "Survey year", y = "Mean species richness per trawl")


## ----biom-space-time-plot, fig.height=8, fig.width=15, echo=FALSE, dev="png", dpi = 300----
#| fig-align: center
library("sf")
coast <- read_sf(here("data", "nl_coast.shp"))
ggplot(shrimp) +
  geom_point(aes(x = long, y = lat, size = shrimp), alpha = 0.5) +
  geom_sf(data = coast) +
  facet_wrap(~year, ncol = 5)


## ----fit-shrimp-space-time----------------------------------------------------
m_spt <- gam(shrimp ~ te(x, y, year, d = c(2,1),
                         bs = c("tp", "cr"), k = c(20, 5)),
             data = shrimp,
             family = tw(),
             method = "REML")


## ----predict-newdata----------------------------------------------------------
new_year <- with(shrimp, tibble(year = seq(min(year), max(year), length.out = 100)))
pred <- predict(m_rich, newdata = new_year, se.fit = TRUE, type = "link")
pred <- bind_cols(new_year, as_tibble(as.data.frame(pred)))
pred


## ----predict-newdata-resp-----------------------------------------------------
ilink <- inv_link(m_rich)                         # inverse link function
crit <- qnorm((1 - 0.89) / 2, lower.tail = FALSE) # or just `crit <- 2`
pred <- mutate(pred, richness = ilink(fit),
               lwr = ilink(fit - (crit * se.fit)), # lower...
               upr = ilink(fit + (crit * se.fit))) # upper credible interval
pred


## ----plot-predictions-richness, fig.height = 4--------------------------------
#| fig-align: center
ggplot(pred, aes(x = year)) + scale_x_continuous(breaks = 2005:2014) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2) +
    geom_line(aes(y = richness)) + labs(y = "Species richness", x = NULL)


## ----spt-example-predict------------------------------------------------------
sp_new <- with(shrimp, expand.grid(x = evenly(x, n = 100), y = evenly(y, n = 100),
                                   year = unique(year)))
sp_pred <- predict(m_spt, newdata = sp_new, se.fit = TRUE) # link scale is default
sp_pred <- bind_cols(as_tibble(sp_new), as_tibble(as.data.frame(sp_pred)))
sp_pred


## ----spt-example-response-scale-----------------------------------------------
ilink <- inv_link(m_spt)
too_far <- exclude.too.far(sp_pred$x, sp_pred$y, shrimp$x, shrimp$y, dist = 0.1)
sp_pred <- sp_pred %>% mutate(biomass = ilink(fit),
                              biomass = case_when(too_far ~ NA_real_,
                                                  TRUE ~ biomass))
sp_pred


## ----spt-example-plot, fig.height = 5.5, dev="png", dpi = 300-----------------
#| fig-align: center
ggplot(sp_pred, aes(x = x, y = y, fill = biomass)) + geom_raster() +
    scale_fill_viridis_c(option = "plasma") + facet_wrap(~ year, ncol = 5) + coord_equal()


## ----show-m-spt---------------------------------------------------------------
m_spt


## ----shrimp-ti-model----------------------------------------------------------
m_ti <- gam(shrimp ~ ti(x, y, year, d = c(2, 1), bs = c("tp", "cr"), k = c(20, 5)) +
                s(x, y, bs = "tp", k = 20) +
                s(year, bs = "cr", k = 5),
            data = shrimp, family = tw, method = "REML")


## ----summary-spt-ti-----------------------------------------------------------
smooths(m_ti)


## ----pred-data-ti-model-------------------------------------------------------
ti_new <- with(shrimp, expand.grid(x = mean(x), y = mean(y), year = evenly(year, n = 100)))

ti_pred <- predict(m_ti, newdata = ti_new, se.fit = TRUE,
                   exclude = c("ti(x,y,year)", "s(x,y)")) #<<

ti_pred <- bind_cols(as_tibble(ti_new), as_tibble(as.data.frame(ti_pred))) %>%
    mutate(biomass = ilink(fit),
           lwr = ilink(fit - (crit * se.fit)),
           upr = ilink(fit + (crit * se.fit)))


## ----pred-data-ti-model-terms, results = "hide"-------------------------------
predict(m_ti, newdata = ti_new, se.fit = TRUE, terms = "s(year)")


## ----plot-ti-marginal-trend, fig.height = 5-----------------------------------
#| fig-align: center
ggplot(ti_pred, aes(x = year)) + geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.3) +
    geom_line(aes(y = biomass)) + labs(y = "Biomass", x = NULL)


## ----predict-via-fitted-values, out.width = "70%"-----------------------------
#| fig-align: center
ti_pred2 <- fitted_values(m_ti, data = ti_new,
                          scale = "response",
                          exclude = c("ti(x,y,year)", "s(x,y)")) #<<

ggplot(ti_pred2, aes(x = year)) + geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.3) +
  geom_line(aes(y = .fitted)) + labs(y = "Biomass", x = NULL)


## ----echo = FALSE, out.width = "80%"------------------------------------------
#| fig-align: center
knitr::include_graphics("resources/miller-bayesian-gam-interpretation-fig.svg")


## ----richness-coefs-----------------------------------------------------------
sm_year <- get_smooth(m_rich, "s(year)") # extract the smooth object from model
idx <- gratia:::smooth_coef_indices(sm_year) # indices of the coefs for this smooth
idx

beta <- coef(m_rich)                     # vector of model parameters
beta[idx]                                # coefs for this smooth


## ----richness-vcov, results = "hide", dependson=-1----------------------------
Vb <- vcov(m_rich) # default is the bayesian covariance matrix
Vb


## ----richness-vcov-print, echo = FALSE, dependson=-1--------------------------
op <- options(width = 170)
Vb
options(op)


## ----richness-xp-matrix, dependson=-1-----------------------------------------
new_year <- with(shrimp, tibble(year = evenly(year, n = 100)))
Xp <- predict(m_rich, newdata = new_year, type = "lpmatrix")
dim(Xp)


## ----richness-reduce-xp, dependson=-1-----------------------------------------
Xp <- Xp[, idx, drop = FALSE]
dim(Xp)


## ----richness-simulate-params, dependson=-1-----------------------------------
set.seed(42)
beta_sim <- rmvn(n = 20, beta[idx], Vb[idx, idx, drop = FALSE])
dim(beta_sim)


## ----richness-posterior-draws, fig.height = 5, fig.show = "hide", dependson=-1----
sm_draws <- Xp %*% t(beta_sim)
dim(sm_draws)
matplot(sm_draws, type = "l")




## ----plot-posterior-smooths, fig.height = 5, dependson=-1---------------------
#| fig-align: center
sm_post <- smooth_samples(m_rich, select = "s(year)", n_draws = 20, seed = 42)
draw(sm_post)


## ----posterior-sim-model, dependson=-1----------------------------------------
beta <- coef(m_rich)   # vector of model parameters
Vb <- vcov(m_rich)     # default is the bayesian covariance matrix
Xp <- predict(m_rich, type = "lpmatrix")
set.seed(42)
beta_sim <- rmvn(n = 1000, beta, Vb) # simulate parameters
eta_p <- Xp %*% t(beta_sim)        # form linear predictor values
mu_p <- inv_link(m_rich)(eta_p)    # apply inverse link function

mean(mu_p[1, ]) # mean of posterior for the first observation in the data
quantile(mu_p[1, ], probs = c(0.025, 0.975))


## ----hist-richness-draws, fig.height = 5, dependson=-1------------------------
#| fig-align: center
ggplot(tibble(richness = mu_p[587, ]), aes(x = richness)) +
    geom_histogram(fill = "grey20", colour = "white") +
    labs(title = "Posterior richness for obs #587")


## ----hist-richness-fitted, fig.height = 4.5, dependson=-1---------------------
#| fig-align: center
rich_post <- fitted_samples(m_rich, n_draws = 1000, quantity = "expectation",
                            data = shrimp, seed = 42)
ggplot(filter(rich_post, .row == 587), aes(x = .fitted)) +
    geom_histogram(fill = "grey20", colour = "white") +
    labs(title = "Posterior richness for obs #587", x = "Richness")


## ----total-biomass-posterior-1, dependson=-1----------------------------------
sp_new <- with(shrimp, expand.grid(x = evenly(x, n = 100), y = evenly(y, n = 100),
                                   year = 2007))
Xp <- predict(m_spt, newdata = sp_new, type = "lpmatrix")

## work out now which points are too far now
too_far <- exclude.too.far(sp_new$x, sp_new$y, shrimp$x, shrimp$y, dist = 0.1)

beta <- coef(m_spt)                  # vector of model parameters
Vb <- vcov(m_spt)                    # default is the bayesian covariance matrix
set.seed(42)
beta_sim <- rmvn(n = 1000, beta, Vb) # simulate parameters
eta_p <- Xp %*% t(beta_sim)          # form linear predictor values
mu_p <- inv_link(m_spt)(eta_p)       # apply inverse link function


## ----total-biomass-posterior-2, dependson = -1--------------------------------
mu_copy <- mu_p              # copy mu_p
mu_copy[too_far, ] <- NA     # set cells too far from data to be NA
total_biomass <- colSums(mu_copy, na.rm = TRUE)  # total biomass over the region

mean(total_biomass)
quantile(total_biomass, probs = c(0.025, 0.975))


## ----hist-biomass-draws, echo = FALSE, dependson=-1---------------------------
#| fig-align: center
ggplot(tibble(biomass = total_biomass), aes(x = biomass)) +
    geom_histogram(fill = "grey20", colour = "white")


## ----biomass-fitted-samples-example, dependson=-1-----------------------------
bio_post <- fitted_samples(
    m_spt, n_draws = 1000, quantity = "expectation",
    data = sp_new[!too_far, ], seed = 42
) %>%
    group_by(.draw) %>%
    summarise(total = sum(.fitted),
              .groups = "drop_last")

with(bio_post, mean(total))
with(bio_post, quantile(total, probs = c(0.025, 0.975)))


## ----hist-biomass-fitted, fig.width = 5, fig.height = 5, dependson=-1---------
#| fig-align: center
ggplot(bio_post, aes(x = total)) +
  geom_histogram(fill = "grey20",
                 colour = "white") +
  labs(x = "Total biomass")


## -----------------------------------------------------------------------------
spp_url <- here::here("data", "simulated-gradient.csv")
gradient <- read_csv(spp_url, col_types = "dd")
gradient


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




## ----temporal-model-edf-------------------------------------------------------
model_edf(m_reml, m_gcv)


## ----temporal-residual-lags---------------------------------------------------
residual_correlation(m_reml, lag_max = 1)
residual_correlation(m_gcv, lag_max = 1)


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




## ----fit-correlated-data-bam-0, fig.width=10, fig.height=3.4, out.width="72%"----
#| fig-align: center
m <- bam(y ~ s(time, k = 10), data = df, method = "fREML")
residual_correlation_plot(m, lag_max = 10) +
  scale_x_continuous(breaks = 0:10) + labs(title = NULL)


## ----fit-correlated-data-bam-1------------------------------------------------
b_ar1 <- bam(y ~ s(time, k = 20), data = df,
             rho = 0.35, method = "fREML")


## ----bam-residual-comparison, fig.width=12, fig.height=3.6, out.width="85%"----
#| fig-align: center
b_ind <- update(b_ar1, rho = 0)
p_ind <- residual_correlation_plot(b_ind, lag_max = 10)
p_ar1 <- residual_correlation_plot(b_ar1, lag_max = 10)
(p_ind + labs(title = "Independent errors") | p_ar1 + labs(title = "AR(1) errors")) &
  scale_x_continuous(breaks = 0:10) & coord_cartesian(ylim = c(-0.3, 1))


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


## ----ncv-package, include=FALSE-----------------------------------------------
# If needed, install naboer from R-universe
# install.packages("naboer",
#   repos = c("https://gavinsimpson.r-universe.dev", "https://cloud.r-project.org"))


## ----ncv-sim-folds, fig.width=11.7, fig.height=3.1, cache=FALSE---------------
#| fig-align: center
library("naboer")

sim_folds <- neighbourhoods(df, index = time, within = "key",
  temporal = temporal_window(time_span(5, "observations")))
autoplot(sim_folds, folds = 50) +
  theme_minimal(base_size = 16) + theme(legend.position = "none")


## ----ncv-sim-models-----------------------------------------------------------
m_loo <- gam(y ~ s(time, k = 20), data = df, method = "NCV")
m_ncv <- gam(y ~ s(time, k = 20), data = df, method = "NCV",
  nei = as_nei(sim_folds))


## ----ncv-sim-trends, echo=FALSE, fig.width=13, fig.height=3.7-----------------
#| fig-align: center
sim_plot <- function(model, label) {
  fv <- fitted_values(model)
  plt +
    geom_ribbon(data = fv, aes(y = NULL, ymin = .lower_ci, ymax = .upper_ci),
      fill = "hotpink", alpha = 0.2) +
    geom_line(data = fv, aes(y = .fitted), colour = "hotpink", linewidth = 1.4) +
    coord_cartesian(ylim = c(-1.9, 7)) +
    labs(title = label, x = "Time", y = "Response")
}
ncv_plt <- sim_plot(m_ncv, "NCV")
sim_plot(m_loo, "Leave one out") | (ncv_plt + labs(title = "Omit five on either side"))


## ----compare-all-methods, echo=FALSE, fig.width=14, fig.height=4.8------------
#| fig-align: center
sim_plot(m_ar1$gam, "gamm() with estimated ρ") +
  sim_plot(b_ar1, "bam() with ρ = 0.35") +
  (ncv_plt + labs(title = "gam() with NCV")) +
  plot_layout(ncol = 3)


## ----ncv-soil-data------------------------------------------------------------
data("balruddery_2019", package = "naboer")
soil <- balruddery_2019
soil$day <- as.numeric(soil$date - min(soil$date))


## ----ncv-soil-plot, echo=FALSE, fig.width=11.7, fig.height=3.8----------------
#| fig-align: center
soil_plot <- ggplot(soil, aes(date, vwc)) +
  geom_line(colour = "grey45", linewidth = 0.6) +
  scale_x_date(breaks = seq(min(soil$date), max(soil$date), by = "month"),
    date_labels = "%b", expand = expansion(mult = 0.01)) +
  labs(x = NULL, y = "Volumetric water content (%)")
soil_plot


## ----ncv-soil-folds-----------------------------------------------------------
soil_folds <- neighbourhoods(soil, index = date,
  temporal = temporal_window(time_span(20, "days")))
july <- match(as.Date("2019-07-02"), soil$date)


## ----ncv-soil-window, echo=FALSE, fig.width=11.7, fig.height=3.8--------------
#| fig-align: center
omit <- omission_indices(soil_folds, july)[[1]]
target <- assessment_indices(soil_folds, july)[[1]]
soil_window <- soil
soil_window$role <- "Fit"
soil_window$role[omit] <- "Omit"
soil_window$role[target] <- "Score"
ggplot(soil_window, aes(date, vwc)) +
  geom_line(colour = "grey75") +
  geom_point(aes(colour = role, shape = role), size = 3) +
  scale_colour_manual(values = c(Fit = "grey40", Omit = "#D88300", Score = "#0072B2")) +
  scale_shape_manual(values = c(Fit = 16, Omit = 17, Score = 15)) +
  scale_x_date(breaks = soil$date[july] + (-3:3) * 10, date_labels = "%d %b") +
  coord_cartesian(xlim = soil$date[july] + c(-35, 35)) +
  labs(x = NULL, y = "Volumetric water content (%)", colour = NULL, shape = NULL)


## ----ncv-soil-models----------------------------------------------------------
soil_loo <- gam(vwc ~ s(day, k = 20), data = soil,
  method = "NCV", na.action = na.fail)
soil_ncv <- gam(vwc ~ s(day, k = 20), data = soil,
  method = "NCV", nei = as_nei(soil_folds), na.action = na.fail)


## ----ncv-soil-trends, echo=FALSE, fig.width=11.7, fig.height=4.2--------------
#| fig-align: center
soil_curves <- bind_rows(
  "Leave one day out" = add_fitted(soil, soil_loo),
  "Omit 20 days on either side" = add_fitted(soil, soil_ncv),
  .id = "scheme"
)
soil_plot +
  geom_line(data = soil_curves, aes(y = .fitted, colour = scheme, linetype = scheme),
    linewidth = 1.3) +
  scale_colour_manual(values = c("#B74913", "#006B85")) +
  scale_linetype_manual(values = c("longdash", "solid")) +
  labs(colour = NULL, linetype = NULL) +
  theme(legend.position = "top", legend.key.width = grid::unit(2.5, "lines"))


## ----ncv-soil-diagnostics, echo=FALSE-----------------------------------------
soil_summary <- function(model) {
  tibble(`Smooth EDF` = edf(model)$.edf,
    `Residual correlation at lag 1` = residual_correlation(model, lag_max = 1)$correlation[2])
}
bind_rows("Leave one day out" = soil_summary(soil_loo),
          "Omit 20 days on either side" = soil_summary(soil_ncv),
          .id = "Cross-validation") |>
  kable(digits = 2)


## ----ncv-soil-se, results="hide"----------------------------------------------
predict(soil_ncv, newdata = soil[july, ], se.fit = TRUE)$se.fit


## ----ncv-covariance-options, echo=FALSE---------------------------------------
soil_jack <- update(soil_ncv, nei = as_nei(soil_folds, jackknife = TRUE))
soil_ind <- update(soil_ncv, nei = as_nei(soil_folds, jackknife = FALSE))
july_se <- function(model) {
  unname(predict(model, newdata = soil[july, ], se.fit = TRUE)$se.fit)
}
tibble(
  `Setting in as_nei()` = c("Default", "jackknife = TRUE", "jackknife = FALSE"),
  `Coefficient covariance` = c("Adjusted for local dependence", "Raw jackknife", "Standard Bayesian"),
  `SE on 2 July (percentage points)` = vapply(list(soil_ncv, soil_jack, soil_ind), july_se, numeric(1))
) |> kable(digits = 2)


## ----rain-lag-histories, cache=FALSE------------------------------------------
set.seed(42)
rain <- sample(c(rep(0, 10), 1:25), 365, replace = TRUE)
rain_hist <- embed(rain, 7)
lag_days <- matrix(0:6, nrow(rain_hist), 7, byrow = TRUE)

# Simulate soil moisture (% by volume). The gain levels off with rain and fades with time.
gain <- 5 * (1 - exp(-rain_hist / 8)) * exp(-lag_days / 2)
moisture <- 15 + rowSums(gain) + rnorm(nrow(rain_hist))


## ----rain-lag-fit, cache=FALSE------------------------------------------------
m_lag <- gam(moisture ~ ti(rain_hist, lag_days, mc = c(TRUE, FALSE)),
             method = "REML")


## ----rain-pulse-contrast, cache=FALSE-----------------------------------------
pulse <- expand.grid(rain_hist = c(10, 20), lag_days = 0:6)
dry <- mutate(pulse, rain_hist = 0)
pulse <- mutate(pulse, change = predict(m_lag, pulse) - predict(m_lag, dry))


## ----rain-pulse-plot, echo=FALSE, cache=FALSE, fig.width=11.7, fig.height=3.5----
#| fig-align: center
#| fig-alt: "The fitted soil moisture increase is greatest on the day of rain, about 3.3 percentage points for 10 mm and 4.5 for 20 mm. Both curves approach zero over the following six days."
ggplot(pulse, aes(lag_days, change, colour = factor(rain_hist),
                  shape = factor(rain_hist))) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_colour_manual(values = c("#025196", "#B34D16")) +
  scale_x_continuous(breaks = 0:6) +
  labs(x = "Days since rain", y = "Change in soil moisture\n(percentage points)",
       colour = "Rainfall (mm)", shape = "Rainfall (mm)") +
  theme(legend.position = "right")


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
