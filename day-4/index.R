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



## ----ozone-inference-model, include=FALSE-------------------------------------
ozone_data <- read_csv(here("data", "ozone.csv"), show_col_types = FALSE)
ozone_tw <- gam(O3 ~ s(temp) + s(ibh) + s(ibt), family = tw(link = "log"),
                data = ozone_data, method = "ML")
temp_grid <- data_slice(ozone_tw, temp = seq(min(ozone_data$temp), max(ozone_data$temp)))
ozone_pointwise <- confint(ozone_tw, parm = "s(temp)", data = temp_grid,
                           type = "confidence", overall_uncertainty = TRUE)
at_70 <- filter(ozone_pointwise, temp == 70)


## ----ozone-pointwise-band, cache=FALSE, echo=FALSE, fig.width=8, fig.height=4.8----
#| fig-alt: "The fitted air temperature smooth with its pointwise band. A pink vertical segment marks the interval at 70 degrees Fahrenheit."
ozone_band <- ggplot(ozone_pointwise, aes(temp, .estimate)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), fill = "grey80") +
  geom_hline(yintercept = 0, colour = "grey55") +
  geom_line() +
  labs(x = "Air temperature (°F)", y = "Contribution to log mean ozone")
ozone_band +
  geom_linerange(data = at_70, aes(ymin = .lower_ci, ymax = .upper_ci),
                 colour = "#e83e8c", linewidth = 1.4) +
  geom_point(data = at_70, colour = "#e83e8c", size = 2.5)


## ----coverage-across-temperatures, include=FALSE------------------------------
coverage_design <- tibble(temp = seq(40, 80, by = 0.5))
true_effect <- with(coverage_design, exp(-0.5 * ((temp - 60) / 6)^2))
true_effect <- true_effect - mean(true_effect)
true_mean <- 2 + true_effect
set.seed(2026)
covered <- replicate(1000, {
  sim_data <- mutate(coverage_design, y = true_mean + rnorm(n(), sd = 0.25))
  sim_fit <- gam(y ~ s(temp), data = sim_data, method = "REML")
  interval <- confint(sim_fit, parm = "s(temp)", data = coverage_design,
                      level = 0.95, overall_uncertainty = TRUE, shift = TRUE)
  interval$.lower_ci <= true_mean & true_mean <= interval$.upper_ci
})
coverage_by_temp <- mutate(coverage_design, coverage = rowMeans(covered))


## ----plot-coverage-across-temperatures, cache=FALSE, echo=FALSE, fig.width=8, fig.height=4.4----
#| fig-alt: "In 1,000 simulated datasets, coverage falls below the 95% target around 60 degrees Fahrenheit and exceeds it in other parts of the temperature range."
ggplot(coverage_by_temp, aes(temp, coverage)) +
  geom_hline(yintercept = 0.95, colour = "grey45", linetype = "dotted") +
  geom_line(colour = "#025196") +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  labs(x = "Temperature (°F)", y = "Coverage across 1,000 refits")


## ----ozone-simultaneous-limits, cache=FALSE-----------------------------------
library("gratia")
set.seed(42)
ozone_simultaneous <- confint(ozone_tw, parm = "s(temp)", data = temp_grid,
    type = "simultaneous", level = 0.95, nsim = 10000, overall_uncertainty = TRUE)


## ----ozone-simultaneous-band, cache=FALSE, echo=FALSE, fig.width=8, fig.height=4.8----
#| fig-alt: "Blue simultaneous limits surround the narrower grey pointwise ribbon over the full range of air temperatures."
ozone_band +
  geom_line(data = ozone_simultaneous, aes(y = .lower_ci), colour = "#025196") +
  geom_line(data = ozone_simultaneous, aes(y = .upper_ci), colour = "#025196")


## ----ozone-posterior-band-crossings, cache=FALSE------------------------------
ozone_curves <- add_fitted_samples(temp_grid, ozone_tw, n_draws = 100, seed = 2026,
    scale = "linear_predictor", exclude = c("s(ibh)", "s(ibt)")) |>
  mutate(.value = .fitted - coef(ozone_tw)[["(Intercept)"]]) |>
  left_join(select(ozone_simultaneous, temp, .lower_ci, .upper_ci), by = "temp") |>
  mutate(outside = any(.value < .lower_ci | .value > .upper_ci), .by = .draw)


## ----plot-ozone-band-crossings, cache=FALSE, echo=FALSE, fig.width=8, fig.height=4.2----
#| fig-align: center
#| fig-alt: "One hundred posterior temperature smooths with blue simultaneous limits. A whole curve is pink if it crosses a limit anywhere and grey if it stays inside."
n_outside <- n_distinct(ozone_curves$.draw[ozone_curves$outside])
ggplot(ozone_curves, aes(temp, .value, group = .draw)) +
  geom_line(data = filter(ozone_curves, !outside), colour = "grey65", alpha = 0.45) +
  geom_line(data = filter(ozone_curves, outside), colour = "#e83e8c", linewidth = 0.8) +
  geom_line(data = ozone_simultaneous, aes(temp, .lower_ci),
            inherit.aes = FALSE, colour = "#025196", linewidth = 0.85) +
  geom_line(data = ozone_simultaneous, aes(temp, .upper_ci),
            inherit.aes = FALSE, colour = "#025196", linewidth = 0.85) +
  labs(x = "Air temperature (°F)", y = "Log-scale effect")


## ----ozone-summary-smooth-test------------------------------------------------
summary(ozone_tw)$s.table["s(ibt)", , drop = FALSE]


## ----ozone-temperature-aic----------------------------------------------------
ozone_linear <- update(ozone_tw, . ~ temp + s(ibh) + s(ibt))
AIC(ozone_linear, ozone_tw)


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


## ----rat-growth-observations, echo=FALSE, cache=FALSE, fig.width=10, fig.height=4.2----
#| fig-align: center
#| fig-alt: "Three treatment panels show repeated head heights for individual rats. Head height generally increases with age. Rats differ within each group, and some have shorter follow-up."
rats <- read_table(here("data", "rats.txt"), col_types = "dddddddddddd-") |>
  filter(!is.na(response)) |>
  mutate(subject = factor(subject),
         treatment = factor(group, levels = c(3, 1, 2),
                            labels = c("Control", "Low dose", "High dose")))

rat_panel <- ggplot(rats, aes(x = time)) +
  facet_wrap(vars(treatment), nrow = 1) +
  scale_x_continuous(breaks = c(50, 70, 90, 110)) +
  coord_cartesian(ylim = range(rats$response)) +
  labs(x = "Age (days)", y = "Head height (pixels)")

rat_panel +
  geom_line(aes(y = response, group = subject), colour = "grey55") +
  geom_point(aes(y = response), colour = "grey30", size = 1)


## ----rat-growth-hgam-fit------------------------------------------------------
m6_hgam <- gam(response ~ s(time, k = 7) + s(time, treatment, bs = "fs", k = 7) +
                 s(time, subject, bs = "fs", k = 4), data = rats, method = "REML")


## ----rat-growth-hgam-curves, echo=FALSE, cache=FALSE, fig.width=10, fig.height=4.0----
#| fig-align: center
#| fig-alt: "In each treatment panel the thick blue line is the shared growth curve. Thin grey fitted curves show individual rats over the ages at which each rat was followed."
rat_grid <- rats |>
  reframe(time = seq(min(time), max(time), by = 1), .by = c(treatment, subject))
rat_grid$individual <- predict(m6_hgam, newdata = rat_grid, type = "response")
rat_grid$shared <- predict(m6_hgam, newdata = rat_grid, type = "response",
                           exclude = "s(time,subject)")
treatment_curves <- distinct(rat_grid, treatment, time, shared)

rat_panel +
  geom_line(data = rat_grid, aes(y = individual, group = subject), colour = "grey60") +
  geom_point(data = filter(rat_grid, n() == 1, .by = subject),
             aes(y = individual), colour = "grey40", size = 1.5) +
  geom_line(data = treatment_curves, aes(y = shared), colour = "#025196", linewidth = 1.2)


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


## ----ncv-sim-fold-roles, fig.width=11.7, fig.height=3.1, cache=FALSE----------
#| fig-align: center
library("naboer")

sim_folds <- neighbourhoods(df, index = time, within = "key",
  temporal = temporal_window(time_span(5, "observations")))
autoplot(sim_folds, folds = 50) +
  scale_colour_manual(values = c(analysis = "#737373", omitted = "#E83E8C",
                                 assessment = "#0072B2"), drop = FALSE) +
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


## ----ncv-soil-fold-roles, echo=FALSE, fig.width=11.7, fig.height=3.8----------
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
  scale_colour_manual(values = c(Fit = "grey40", Omit = "#E83E8C", Score = "#0072B2")) +
  scale_shape_manual(values = c(Fit = 16, Omit = 17, Score = 15)) +
  scale_x_date(breaks = soil$date[july] + (-3:3) * 10, date_labels = "%d %b") +
  coord_cartesian(xlim = soil$date[july] + c(-35, 35)) +
  labs(x = NULL, y = "Volumetric water content (%)", colour = NULL, shape = NULL)


## ----ncv-soil-models----------------------------------------------------------
soil_loo <- gam(vwc ~ s(day, k = 20), data = soil,
  method = "NCV", na.action = na.fail)
soil_ncv <- gam(vwc ~ s(day, k = 20), data = soil,
  method = "NCV", nei = as_nei(soil_folds), na.action = na.fail)


## ----ncv-soil-smooth-comparison, echo=FALSE, fig.width=11.7, fig.height=4.2----
#| fig-align: center
soil_curves <- bind_rows(
  "Leave one day out" = add_fitted(soil, soil_loo),
  "Omit 20 days on either side" = add_fitted(soil, soil_ncv),
  .id = "scheme"
)
soil_plot +
  geom_line(data = soil_curves, aes(y = .fitted, colour = scheme),
    linewidth = 1.3) +
  scale_colour_manual(values = c("Leave one day out" = "#E83E8C",
                                 "Omit 20 days on either side" = "#006B85")) +
  labs(colour = NULL) +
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


## ----chicago-exposure-histories-----------------------------------------------
data("chicago", package = "gamair")
exposure_history <- function(x) {
  sapply(0:5, function(days) dplyr::lag(x, n = days))
}

pm_days <- chicago |>
  mutate(pm10 = exposure_history(pm10median),
         lag = matrix(0:5, nrow = n(), ncol = 6, byrow = TRUE))


## ----chicago-distributed-lag-fit, include=FALSE, dependson="chicago-exposure-histories"----
chicago_lag <- pm_days |>
  mutate(o3 = exposure_history(o3median), tmp = exposure_history(tmpd))

chicago_fit <- bam(death ~ s(time, bs = "cr", k = 200) +
    te(pm10, lag, k = c(10, 5)) +
    te(o3, tmp, lag, k = c(8, 8, 5)),
  data = chicago_lag, family = poisson())


## ----chicago-pm10-lag-overlay, echo=FALSE, cache=FALSE, fig.width=12, fig.height=4.6----
#| fig-align: center
#| fig-alt: "Six directly labelled curves on a common log scale over the full range of centred PM₁₀ readings. The lag-0 curve rises steeply, while the lag-5 curve slopes down. Rug marks show that few readings exceed 100."
pm_range <- range(chicago$pm10median, na.rm = TRUE)
pm_full_grid <- expand_grid(
  pm10 = seq(pm_range[1], pm_range[2], length.out = 200), lag = 0:5)
pm_curves <- smooth_estimates(chicago_fit, select = "te(pm10,lag)", data = pm_full_grid)

ggplot(pm_curves, aes(pm10, .estimate, colour = factor(lag))) +
  geom_rug(data = chicago, aes(x = pm10median), inherit.aes = FALSE,
    sides = "b", colour = "grey40", alpha = 0.25, linewidth = 0.25, na.rm = TRUE) +
  geom_line(linewidth = 1) +
  geom_text(data = filter(pm_curves, pm10 == min(pm10)), aes(label = paste("Lag", lag)),
    nudge_x = -4, hjust = 1, colour = "grey20") +
  ggokabeito::scale_colour_okabe_ito(order = c(5, 6, 3, 7, 2, 9), guide = "none") +
  scale_x_continuous(breaks = seq(-50, 300, 50), expand = expansion(mult = c(0.10, 0.02))) +
  labs(x = "PM₁₀ (centred reading)", y = "f(PM₁₀, ℓ)  (log scale)")


## ----chicago-pm10-smooth, echo=FALSE, cache=FALSE, fig.width=12, fig.height=4.6----
#| fig-align: center
#| fig-alt: "Six curves show the percentage change in expected deaths with PM₁₀. All cross zero at the reference reading. The same-day curve rises with PM₁₀, the lag-one curve is nearly flat, and the lag-five curve slopes down."
pm10_quartiles <- quantile(chicago$pm10median, c(0.25, 0.75), na.rm = TRUE)
pm_grid <- expand_grid(pm10 = sort(unique(c(seq(-25, 40), pm10_quartiles))), lag = 0:5)
pm_smooth <- smooth_estimates(chicago_fit, select = "te(pm10,lag)", data = pm_grid) |>
  group_by(lag) |>
  mutate(change = 100 * expm1(.estimate - .estimate[pm10 == pm10_quartiles[1]])) |>
  ungroup()

ggplot(pm_smooth, aes(pm10, change)) +
  geom_hline(yintercept = 0, colour = "grey65") +
  geom_vline(xintercept = pm10_quartiles[1], colour = "grey45", linetype = "dotted") +
  geom_line(colour = "#025196", linewidth = 1) +
  geom_point(data = filter(pm_smooth, pm10 == pm10_quartiles[2]), colour = "#025196", size = 2.8) +
  facet_wrap(vars(lag), nrow = 2, labeller = label_both) +
  labs(x = "PM₁₀ (centred reading)", y = "Change in expected deaths (%)")


## ----chicago-pm10-contrast, echo=FALSE, cache=FALSE---------------------------
# Repeat Friday's complete history once for each lag to be compared.
low_pm <- high_pm <- chicago_lag[rep(23, 6), ]
# Row 1 changes today's reading, row 2 changes yesterday's, and so on.
diag(low_pm$pm10) <- pm10_quartiles[1]
diag(high_pm$pm10) <- pm10_quartiles[2]

Xdiff <- predict(chicago_fit, high_pm, type = "lpmatrix") -
  predict(chicago_fit, low_pm, type = "lpmatrix")
log_ratio <- drop(Xdiff %*% coef(chicago_fit))
se <- sqrt(rowSums((Xdiff %*% vcov(chicago_fit)) * Xdiff))
pm10_by_lag <- tibble(
  lag = 0:5,
  change = 100 * expm1(log_ratio),
  lower = 100 * expm1(log_ratio - qnorm(0.975) * se),
  upper = 100 * expm1(log_ratio + qnorm(0.975) * se)
)


## ----chicago-pm10-by-lag, echo=FALSE, cache=FALSE, fig.width=11.7, fig.height=4.0----
#| fig-align: center
#| fig-alt: "Six lag-specific estimates with pointwise 95% intervals. The same-day estimate is just above zero and its interval crosses zero. Only the interval at three days lies wholly above zero."
ggplot(pm10_by_lag, aes(lag, change)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_pointrange(aes(ymin = lower, ymax = upper), colour = "#025196") +
  scale_x_continuous(breaks = 0:5) +
  labs(x = "Days between the PM₁₀ reading and the death count",
       y = "Change in expected daily deaths (%)")




## ----chicago-ozone-temperature-all-lags, echo=FALSE, cache=FALSE, fig.width=12, fig.height=5.3----
#| fig-align: center
#| fig-alt: "Six ozone and temperature surfaces share one percentage scale. The top row shows lags 0, 1 and 2, and the bottom row shows lags 3, 4 and 5. At centred ozone zero, moving from 10 to 20 degrees Celsius gives 5.7% more expected deaths at lag 0 and fewer at each later lag. The largest decrease is 2.8% at lag 2."
ozone_grid <- expand_grid(o3 = seq(-16, 16, by = 0.5), temp_c = seq(-8, 26, by = 0.5)) |>
  mutate(tmp = 32 + 1.8 * temp_c) |>
  filter(!mgcv::exclude.too.far(o3, tmp, chicago$o3median, chicago$tmpd, dist = 0.05))
ozone_smooth <- smooth_estimates(chicago_fit, select = "te(o3,tmp,lag)",
    data = expand_grid(ozone_grid, lag = 0:5)) |>
  group_by(lag) |>
  mutate(change = 100 * expm1(.estimate - .estimate[o3 == 0 & tmp == 50]),
         temp_c = (tmp - 32) / 1.8) |>
  ungroup()
warm_day <- filter(ozone_smooth, o3 == 0, tmp == 68)

ggplot(ozone_smooth, aes(o3, temp_c, fill = change)) +
  geom_raster() +
  annotate("point", x = 0, y = 10, shape = 21, size = 3, fill = "white") +
  facet_wrap(vars(lag), ncol = 3, labeller = label_both) +
  scale_x_continuous(expand = expansion(0)) +
  scale_y_continuous(expand = expansion(0)) +
  gratia::scale_fill_partial_effect(name = "Change in\nexpected\ndeaths (%)",
    limits = c(-1, 1) * max(abs(ozone_smooth$change))) +
  labs(x = "Ozone (centred, ppb)", y = "Temperature (°C)") +
  theme(panel.background = element_rect(fill = "grey80"), panel.grid = element_blank())


## ----chicago-calendar-smooth, echo=FALSE, cache=FALSE, fig.width=11.7, fig.height=4.2----
#| fig-align: center
#| fig-alt: "The fitted calendar-time smooth shows recurring winter peaks and summer troughs between 1987 and 2000. Two points mark a winter peak and a lower summer value in 1995."
calendar_smooth <- smooth_estimates(chicago_fit, select = "s(time)",
    data = select(chicago, time), overall_uncertainty = FALSE) |>
  add_confint() |>
  mutate(date = as.Date("1987-01-01") + (time - min(chicago$time)))
marked_dates <- filter(calendar_smooth, date %in% as.Date(c("1995-01-26", "1995-07-26")))
winter_minus_summer <- marked_dates$.estimate[1] - marked_dates$.estimate[2]

ggplot(calendar_smooth, aes(date, .estimate)) +
  geom_hline(yintercept = 0, colour = "grey65") +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), fill = "#025196", alpha = 0.18) +
  geom_line(colour = "#025196", linewidth = 0.8) +
  geom_point(data = marked_dates, shape = 21, size = 3, fill = "white") +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
  labs(x = "Calendar year", y = "Time smooth\n(log expected deaths)")
