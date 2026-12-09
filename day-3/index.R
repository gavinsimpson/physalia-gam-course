# Generated from
# day-3/index.qmd
# Run from the course root: source("day-3/index.R", chdir = TRUE)
# Keep the course folders together so data and assets resolve.

## ----setup, include=FALSE, cache=FALSE----------------------------------------
source(here::here("scripts", "plot-setup.R"))
options(htmltools.dir.version = FALSE)
knitr::opts_chunk$set(cache = TRUE, dev = "svglite", echo = TRUE, message = FALSE,
  warning = FALSE, fig.height = 6, fig.width = 1.777777 * 6)

library("gridGraphics")
library("here")
library("mgcv")
library("gratia")
library("ggplot2")
library("purrr")
library("mvnfast")
library("tibble")
library("patchwork")
library("tidyr")
library("knitr")
library("viridis")
library("readr")
library("dplyr")
library("gganimate")
library("marginaleffects")

## plot defaults
theme_set(theme_bw(base_size = 16, base_family = "Fira Sans"))

## constants
anim_width <- 1000
anim_height <- anim_width / 1.77777777
anim_dev <- "png"
anim_res <- 200


## ----beyond-linearity---------------------------------------------------------
n <- 100
set.seed(2)
df <- tibble(x = runif(n),
             y = x + x^2 * 0.2 + rnorm(n) * 0.1)

model <- gam(y ~ x + s(x, m = c(2, 0)),
             data = df, method = "REML")


## ----beyond-linearity-summary-------------------------------------------------
summary(model)


## ----beyond-linearity-plot, out.width = "95%"---------------------------------
#| fig-align: center
draw(model, parametric = TRUE)


## ----finite-diff-img, echo = FALSE--------------------------------------------
#| fig-align: center
knitr::include_graphics("./resources/finite_difference_method.svg")


## ----draw-mcycle, out.width = "70%"-------------------------------------------
#| fig-align: center
data(mcycle, package = "MASS")
m <- gam(accel ~ s(times), data = mcycle, method = "REML")
sm_plt <- draw(m, residuals = TRUE)
sm_plt


## ----derivatives-times-smooth-------------------------------------------------
fd <- derivatives(m, type = "central", unconditional = TRUE)
fd


## ----draw-derivatives-times-smooth, out.width = "90%"-------------------------
#| fig-align: center
fd_plt <- draw(fd) + labs(title = "First derivative s(times)")
sm_plt + fd_plt + plot_layout(ncol = 2)


## ----draw-derivatives-times-smooth-2, out.width = "80%"-----------------------
#| fig-align: center
fd2 <- derivatives(m, order = 2, eps = 0.1, type = "central", unconditional = TRUE)
fd2_plt <- draw(fd2)
fd_plt + fd2_plt + plot_layout(ncol = 2)


## ----draw-derivatives-times-smooth-2-right, out.width = "80%"-----------------
#| fig-align: center
m2 <- gam(accel ~ s(times, m = 3), data = mcycle, method = "REML")
fd2 <- derivatives(m2, order = 2, eps = 0.1, type = "central", unconditional = TRUE)
fd2_plt <- draw(fd2) + labs(title = "Second derivative s(times)")
fd_plt + fd2_plt + plot_layout(ncol = 2)


## ----change-indicators, out.width = "80%"-------------------------------------
#| fig-align: center
fds <- derivatives(m, type = "central", unconditional = TRUE,
  interval = "simultaneous") #<<
m |>                                               # take the model, and
  smooth_estimates(select = "s(times)") |>         # evaluate the smooth
  add_sizer(derivatives = fds, type = "change") |> # add change indicator
  draw()                                           # plot


## ----change-indicators-2, out.width = "80%"-----------------------------------
#| fig-align: center
m |>                                               # take the model, and
  smooth_estimates(select = "s(times)") |>         # evaluate the smooth
  add_sizer(derivatives = fds, type = "sizer") |>  # add sizer change indicator
  draw()                                           # plot


## ----change-indicators-3, out.width = "80%", echo = FALSE---------------------
#| fig-align: center
fd_plt


## -----------------------------------------------------------------------------
d <- data_sim(seed = 2025-12-10, dist = "tweedie")
m <- gam(y ~ s(x0) + s(x1) + s(x2) + s(x3), data = d, family = tw(), method = "REML")


## -----------------------------------------------------------------------------
#| fig-align: center
m |>
  draw()


## -----------------------------------------------------------------------------
#| fig-align: center
m |> derivatives(eps = 0.01) |> # 1% 𝚫 in x
  draw()


## -----------------------------------------------------------------------------
#| fig-align: center
m |> plot(
  deriv = TRUE, pages = 1,
  scheme = 2, scale = 0
)


## -----------------------------------------------------------------------------
#| fig-align: center
m |> plot_slopes(
  variables = "x2", type = "link",
  condition = list("x2")
)


## ----tprs-vs-tensor-product-setup, echo = FALSE-------------------------------
# following shows how tensor product deals nicely with
# badly scaled covariates (range of x 5% of range of z )
test1 <- function(x, z, sx = 0.3, sz = 0.4) {
  x <- x * 20
  (pi ** sx * sz) * (1.2 * exp(-(x - 0.2)^2 / sx^2 - (z - 0.3)^2 / sz^2) +
    0.8 * exp(-(x - 0.7)^2 / sx^2 - ( z - 0.8)^2 / sz^2))
}
n <- 500
x <- runif(n) / 20
z <- runif(n)
xs <- seq(0, 1, length = 30) / 20
zs <- seq(0, 1, length = 30)
pr <- tibble(x = rep(xs, 30), z = rep(zs, rep(30, 30)))
truth <- matrix(test1(pr$x, pr$z), 30, 30)
f <- test1(x, z)
y <- f + rnorm(n) * 0.2
df <- tibble(y = y, x = x, z = z)
truth_df <- pr |> mutate(f = test1(x, z))
m_tprs <- gam(y ~ s(x, z), data = df, method = "REML")
m_te <- gam(y ~ te(x, z), data = df, method = "REML")

truth_plt <- truth_df |>
  ggplot(aes(x = x, y = z, fill = f)) +
    geom_raster() +
    scale_fill_distiller(palette = "RdBu", type = "div") +
    geom_contour(aes(z = f), colour = "black", bins = 8) +
    labs(title = "f(x,z)")


## ----draw-tprs-vs-tensor-product-truth, echo = FALSE--------------------------
#| fig-align: center
old_par <- par(mar = c(0, 2, 0, 0), bg = NA)
truth_plt +
  wrap_elements(panel = ~ persp(xs, zs, truth), clip = FALSE) +
  plot_layout(ncol = 2)
par(old_par)


## ----tprs-vs-tensor-product---------------------------------------------------
df
m_tprs <- gam(y ~ s(x, z), data = df, method = "REML")
m_te   <- gam(y ~ te(x, z), data = df, method = "REML")


## ----draw-tprs-vs-tensor-product, message = FALSE, out.width = "70%", fig.height = 8----
#| fig-align: center
truth_plt + (draw(m_tprs) + coord_cartesian()) + draw(m_te) + plot_layout(ncol = 2, nrow = 2)


## ----interaction-surface-view, echo = FALSE-----------------------------------
view <- list(ratio = c(1, 1, 0.7), persp = FALSE,
             light = ggcube::light(backface_scale = 1))
p_truth <- ggplot(truth_df, aes(x = x, y = z, z = f, fill = f)) +
  ggcube::geom_surface_3d() +
  do.call(ggcube::coord_3d, view) +
  labs(title = "Truth")


## ----draw-interaction-means---------------------------------------------------
draw_mean <- function(model) {
  draw(model, data = pr, constant = coef(model)[1], surface = "3d",
       surface_3d = view, contour = FALSE, rug = FALSE)
}
p_tprs <- draw_mean(m_tprs)
p_te   <- draw_mean(m_te)


## ----draw-tprs-vs-tensor-product-3d, echo = FALSE, dev = "ragg_png", fig.width = 16, fig.height = 5.2, dpi = 180----
#| fig-align: center
#| fig-alt: "Three surfaces on the same axes and colour scale. The truth has a tall peak at low x and z and a smaller peak at higher x and z. The TPRS spreads the peaks into ridges, while the tensor product recovers both peaks."
mean_limits <- range(pretty(c(truth_df$f, predict(m_tprs, newdata = pr),
                              predict(m_te, newdata = pr))))
wrap_plots(p_truth, p_tprs[[1]] + labs(title = "TPRS"),
           p_te[[1]] + labs(title = "Tensor product"), nrow = 1, guides = "collect") &
  ggcube::scale_z_continuous(limits = mean_limits) &
  scale_fill_viridis_c(limits = mean_limits) &
  guides(fill = guide_colourbar(title = "Mean\nresponse")) &
  labs(z = "", caption = NULL) &
  theme(plot.title = element_text(margin = margin(b = 46)),
        plot.margin = margin(6, 10, 6, 16))


## ----plot-tprs-vs-tensor-product-fake, eval = FALSE---------------------------
# layout(matrix(1:3, ncol = 3))
# persp(xs, zs, truth)
# vis.gam(m_tprs)
# vis.gam(m_te)
# layout(1)


## ----plot-tprs-vs-tensor-product, echo = FALSE, fig.width = 6, fig.width = 18----
#| fig-align: center
old_par <- par(mar = c(0, 2, 0, 0), bg = NA)
persp1 <- wrap_elements(panel = ~ persp(xs, zs, truth), clip = FALSE)
persp2 <- wrap_elements(panel = ~ vis.gam(m_tprs), clip = FALSE)
persp3 <- wrap_elements(panel = ~ vis.gam(m_te), clip = FALSE)
plt <- persp1 + labs(title = "Truth") +
  persp2 + labs(title = "TPRS") +
  persp3 + labs(title = "Tensor Product") +
  plot_layout(ncol = 3)
plt
par(old_par)


## ----echo = FALSE, out.width = "50%"------------------------------------------
#| fig-align: center
knitr::include_graphics("resources/wood-gams-2ed-fig-5-17-tensor-product.svg")


## ----eval = FALSE-------------------------------------------------------------
# gam(y ~ f + s(x, by = f), data = data, ....)


## ----eval = FALSE-------------------------------------------------------------
# data$o <- ordered(data$f) # convert f into an ordered factor
# contrasts(data$o) <- "contr.treatment" # reset contrasts to usual
# gam(y ~ o + s(x) + s(x, by = o), data = data, ....)


## ----eval = FALSE-------------------------------------------------------------
# gam(y ~ s(x) + s(x, f, bs = "sz"), data = data, ....)


## ----chick-load-data----------------------------------------------------------
data(ChickWeight)
cw <- ChickWeight |>
  as_tibble() |>
  janitor::clean_names()
cw


## ----chick-factor-by, out.width = "75%"---------------------------------------
#| fig-align: center
m_cw_f <- gam(weight ~ diet + s(time, by = diet),
  data = cw, family = tw(), method = "REML")
draw(m_cw_f, parametric = FALSE)


## ----chick-factor-by-grouped, out.width = "75%"-------------------------------
#| fig-align: center
m_cw_f <- gam(weight ~ diet + s(time, by = diet),
  data = cw, family = tw(), method = "REML")
draw(m_cw_f, parametric = FALSE, grouped = "factor-by")


## ----chick-ordered-factor-by, out.width = "75%"-------------------------------
#| fig-align: center
cw <- cw |> mutate(dieto = ordered(diet))
contrasts(cw$dieto) <- "contr.treatment"
m_cw_o <- gam(weight ~ dieto + s(time) + s(time, by = dieto),
  data = cw, family = tw(), method = "REML")
draw(m_cw_o, parametric = FALSE)


## ----chick-factor-sz, out.width = "75%"---------------------------------------
#| fig-align: center
m_cw_z <- gam(weight ~ s(time) + s(time, diet, bs = "sz"),
  data = cw, family = tw(), method = "REML")
draw(m_cw_z)


## ----conditional-values-cw-sz-------------------------------------------------
#| fig-align: center
m_cw_z |> conditional_values(
  condition = c("time", "diet")
) |> draw()


## ----plot-predictions-cw-sz---------------------------------------------------
#| fig-align: center
m_cw_z |> plot_predictions(
  condition = c("time", "diet")
)


## ----cw-fs-plot, out.width = "60%"--------------------------------------------
#| fig-align: center
m_cw_fs <- gam(
  weight ~
    diet + # parametric effect of treatment means
    s(time, by = diet) + # smooths of time effect per treatment level
    s(time, chick, bs = "fs"), # random smooths per chick
  data = cw, family = tw(), method = "REML"
)
m_cw_fs |> draw(parametric = FALSE, grouped = c("factor-by", "fs"))


## ----ranefs-------------------------------------------------------------------
m_nlme <- lme(travel ~ 1, data = Rail, ~ 1 | Rail, method = "REML")

m_gam  <- gam(travel ~ s(Rail, bs = "re"), data = Rail, method = "REML")


## ----misspecify, echo = FALSE, out.width = "69%"------------------------------
#| fig-align: center
set.seed(15)
model_list = c("right model",
               "wrong distribution",
               "heteroskedasticity",
               "dependent data",
               "wrong functional form")
n <- 60
sigma=1
x <- seq(-1,1, length=n)
model_data <- as.data.frame(expand.grid( x=x,model=model_list))
model_data$y <- 5*model_data$x^2 + 2*model_data$x
for(i in model_list){
  if(i == "right model"){
    model_data[model_data$model==i, "y"] <- model_data[model_data$model==i, "y"]+
      rnorm(n,0, sigma)
  } else if(i == "wrong distribution"){
    model_data[model_data$model==i, "y"] <- model_data[model_data$model==i, "y"]+
      rt(n,df = 3)*sigma
  } else if(i == "heteroskedasticity"){
    model_data[model_data$model==i, "y"] <- model_data[model_data$model==i, "y"]+
      rnorm(n,0, sigma*10^(model_data[model_data$model==i, "x"]))
  } else if(i == "dependent data"){
    model_data[model_data$model==i, "y"] <- model_data[model_data$model==i, "y"]+
      arima.sim(model = list(ar=c(.7)), n = n,sd=sigma)
  } else if(i=="wrong functional form") {
    model_data[model_data$model==i, "y"] <- model_data[model_data$model==i, "y"]+
      rnorm(n,0, sigma) + ifelse(model_data[model_data$model==i, "x"]>0, 5,-5)
  }
}
ggplot(aes(x,y), data= model_data)+
  geom_point()+
  geom_line(color=ifelse(model_data$model=="dependent data", "black",NA))+
  facet_wrap(~model)+
  geom_smooth(method=gam, formula = y~s(x,k=12),method.args = list(method="REML"))+
  theme(strip.text = element_text(size=16))


## ----sims, include=TRUE,echo=TRUE---------------------------------------------
set.seed(2)
n <- 400
x1 <- rnorm(n)
x2 <- rnorm(n)
y_val <- 1 + 2*cos(pi*x1) + 2/(1+exp(-5*(x2)))
y_norm <- y_val + rnorm(n, 0, 0.5)
y_negbinom <- rnbinom(n, mu = exp(y_val),size=10)
y_binom <- rbinom(n,1,prob = exp(y_val)/(1+exp(y_val)))


## ----sims_plot,fig.width = 11, fig.height = 5.5, echo = FALSE-----------------
#| fig-align: center
p1 <- ggplot(data.frame(x = x1, y = y_norm),
             aes(x = x, y = y)) +
    geom_point() + labs(x = "x1", title = "Gaussian")

p2 <- ggplot(data.frame(x = x2, y = y_norm),
             aes(x = x, y = y)) +
    geom_point() + labs(x = "x2", title = "Gaussian")

p3 <- ggplot(data.frame(x = x1, y = y_negbinom),
             aes(x = x, y = y)) +
    geom_point() + labs(x = "x1", title = "Negative binomial")

p4 <- ggplot(data.frame(x = x2, y = y_negbinom),
             aes(x = x, y = y)) +
    geom_point() + labs(x = "x2", title = "Negative binomial")

p5 <- ggplot(data.frame(x = x1, y = y_binom),
             aes(x = x, y = y)) +
    geom_point() + labs(x = "x1", title = "Binomial")

p6 <- ggplot(data.frame(x = x2, y = y_binom),
             aes(x = x, y = y)) +
    geom_point() + labs(x = "x2", title = "Binomial")

#plot_grid(p1, p3, p5, p2, p4, p6, ncol = 3, align = "hv", axis = "lrtb")
wrap_plots(p1, p3, p5, p2, p4, p6, ncol = 3)


## ----gam_check_norm1, fig.keep="none", include=TRUE,echo=TRUE, fig.width=11, fig.height = 5.5, fig.align="center"----
norm_model_1 <- gam(y_norm ~ s(x1, k = 4) + s(x2, k = 4), method = "REML")
set.seed(42)
gam.check(norm_model_1)


## ----gam_check_norm2, fig.keep="none", include=TRUE, echo=TRUE, fig.width=15, fig.height = 5.5,fig.align="center"----
norm_model_2 <- gam(y_norm ~ s(x1, k = 12) + s(x2, k = 4), method = "REML")
set.seed(42)
gam.check(norm_model_2)


## ----gam_check_norm3, fig.keep="none", include=TRUE, echo=TRUE----------------
norm_model_3 <- gam(y_norm ~ s(x1, k = 12) + s(x2, k = 12),method = "REML")
set.seed(42)
gam.check(norm_model_3)


## ----gam_check_norm4, echo = FALSE, fig.height = 12, out.width = "50%"--------
#| fig-align: center
p1 <- draw(norm_model_1)
p2 <- draw(norm_model_2)
p3 <- draw(norm_model_3)

## plot_grid(p1, p2, p3, nrow = 3, align = "hv", axis = "lrtb")
wrap_plots(p1, p2, p3, nrow = 3)


## ----alt-basis-dim-check-1----------------------------------------------------
norm_model_1 <- gam(y_norm ~ s(x1, k = 4) + s(x2, k = 4), method = "REML")
k.check(norm_model_1)


## ----alt-basis-dim-check-2----------------------------------------------------
res <- resid(norm_model_1, type = "deviance")

res_model <- gam(
  res ~ s(x1, k = 12) + s(x2, k = 12), # <-- increased k
  method = "REML",
  family = quasi(link = "identity", variance = "constant")
)

edf(res_model)


## ----alt-basis-dim-check-3, out.width = "85%"---------------------------------
#| fig-align: center
draw(res_model)


## ----gam_check_plots1, results="hide", fig.width=12, fig.height=5, out.width="75%", fig.align="center"----
norm_model <- gam(y_norm ~ s(x1, k = 12) + s(x2, k = 12), method = "REML")
set.seed(42)
gam.check(norm_model, rep = 500)


## ----gam_check_plots2, results="hide", fig.width=12, fig.height=5, out.width="75%", fig.align="center"----
pois_model <- gam(y_negbinom ~ s(x1, k = 12) + s(x2, k = 12),
                  family = poisson(), method = "REML")
set.seed(42)
gam.check(pois_model, rep = 500)


## ----gam_check_plots3, results="hide", fig.width=12, fig.height=5, out.width="75%", fig.align="center"----
negbin_model <- update(pois_model, family = nb())
set.seed(42)
gam.check(negbin_model, rep = 500)


## ----appraise-gam-check-example, fig.width=12, fig.height=5.4, out.width="78%", fig.align="center"----
appraise(negbin_model, method = "simulate", n_simulate = 500, seed = 42)


## ----diagnostic-qq, fig.width=7.5, fig.height=5, out.width="100%"-------------
qq_plot(negbin_model, method = "simulate",
        n_simulate = 500, seed = 42)


## ----diagnostic-worm, fig.width=13, fig.height=3.8, out.width="90%", fig.align="center", echo=1----
worm <- function(m) worm_plot(m, method = "simulate", n_simulate = 500, seed = 42)
(worm(pois_model) + labs(title = "Poisson", subtitle = NULL)) +
  (worm(negbin_model) + labs(title = "Negative binomial", subtitle = NULL)) &
  coord_cartesian(ylim = c(-3, 3))


## ----count-rootogram, fig.width=8, fig.height=5, out.width="100%"-------------
rg <- rootogram(pois_model, max_count = 15)
draw(rg, type = "hanging", warn_limits = FALSE)


## ----predictive-counts, fig.width=13, fig.height=3.4, out.width="93%", fig.align="center", echo=1:2----
pp_pois <- posterior_predictive_plot(pois_model, n = 500, seed = 42)
pp_nb <- posterior_predictive_plot(negbin_model, n = 500, seed = 42)
(pp_pois + labs(title = "Poisson")) + (pp_nb + labs(title = "Negative binomial")) &
  coord_cartesian(xlim = c(0, 12)) &
  scale_x_continuous(breaks = seq(0, 12, 2)) &
  labs(x = "Count", y = "Proportion of observations", subtitle = NULL)


## ----predictive-tail, fig.width=12, fig.height=3.4, out.width="82%", fig.align="center", echo=1----
large_counts <- function(model) {
  posterior_samples(model, n_draws = 500, seed = 42) |>
    summarise(n_large = sum(.response >= 200), .by = .draw)
}
bind_rows(Poisson = large_counts(pois_model),
          `Negative binomial` = large_counts(negbin_model), .id = "model") |>
  mutate(model = factor(model, levels = c("Poisson", "Negative binomial"))) |>
  ggplot(aes(n_large)) +
  geom_bar(fill = "#025196", width = 0.8) +
  geom_vline(xintercept = sum(y_negbinom >= 200), colour = "#C54115", linewidth = 1) +
  facet_wrap(~ model) +
  scale_x_continuous(breaks = seq(0, 14, 2)) +
  labs(x = "Number of counts of 200 or more in a dataset", y = "Number of simulations")


## ----pit-step, echo=FALSE, fig.width=7.6, fig.height=5.1, out.width="100%"----
pit_example <- tibble(count = -1:7, probability = ppois(count, lambda = 2))
pit_limits <- ppois(1:2, lambda = 2)
ggplot(pit_example, aes(count, probability)) +
  geom_step(colour = "#025196", linewidth = 1) +
  geom_point(colour = "#025196", size = 2) +
  annotate("segment", x = 2, xend = 2, y = pit_limits[1], yend = pit_limits[2],
           colour = "#C54115", linewidth = 2.4) +
  annotate("segment", x = -0.7, xend = 2, y = pit_limits, yend = pit_limits,
           linetype = 2, colour = "#C54115") +
  annotate("text", x = 2.25, y = mean(pit_limits), label = "Draw from this interval",
           hjust = 0, colour = "#A53310", size = 5) +
  scale_x_continuous(breaks = 0:6) +
  scale_y_continuous(breaks = c(0, round(pit_limits, 2), 1)) +
  coord_cartesian(xlim = c(-0.5, 6.5)) +
  labs(x = "Count", y = "Cumulative probability")


## ----pit-quantile, fig.width=13, fig.height=3.6, out.width="91%", fig.align="center", echo=1:2----
pit_plot <- residuals_hist_plot(negbin_model, type = "pit", seed = 42)
normal_plot <- residuals_hist_plot(negbin_model, type = "quantile", seed = 42)
(pit_plot + labs(title = "PIT residuals", subtitle = NULL)) +
  (normal_plot + labs(title = "Quantile residuals", subtitle = NULL))


## ----compare-quantile, fig.width=13, fig.height=4, out.width="94%", fig.align="center", echo=1:2----
q_pois <- residuals_linpred_plot(pois_model, type = "quantile", seed = 42)
q_nb <- residuals_linpred_plot(negbin_model, type = "quantile", seed = 42)
(q_pois + labs(title = "Poisson", subtitle = NULL)) +
  (q_nb + labs(title = "Negative binomial", subtitle = NULL)) &
  coord_cartesian(ylim = c(-6, 6))


## ----dharma-gratia, fig.width=13, fig.height=3.6, out.width="90%", fig.align="center", echo=1:2----
p_sim <- residuals_linpred_plot(pois_model, type = "dharma", seed = 42)
nb_sim <- residuals_linpred_plot(negbin_model, type = "dharma", seed = 42)
(p_sim + labs(title = "Poisson", subtitle = NULL)) +
  (nb_sim + labs(title = "Negative binomial", subtitle = NULL))


## ----dharma-dispersion--------------------------------------------------------
sim_pois <- DHARMa::simulateResiduals(pois_model, n = 500, seed = 42)
sim_nb <- DHARMa::simulateResiduals(negbin_model, n = 500, seed = 42)
test_pois <- DHARMa::testDispersion(sim_pois, plot = FALSE)
test_nb <- DHARMa::testDispersion(sim_nb, plot = FALSE)


## ----interaction-residuals, fig.width=13, fig.height=3.3, out.width="83%", fig.align="center", echo=1:5----
set.seed(306)
xz <- data.frame(x = runif(4000, -1, 1), z = runif(4000, -1, 1))
xz$y <- 4 * xz$x * xz$z + rnorm(4000)
additive <- gam(y ~ s(x) + s(z), data = xz, method = "REML")
separate <- residuals_covariate_plot(additive, type = "pearson")
separate & labs(title = NULL, subtitle = NULL)


## ----interaction-map----------------------------------------------------------
residual_map <- function(model) {
  scalable_residuals_covariate_plot(
    model, type = "pearson",
    covariates = character(),
    pairs = list(c("x", "z")), bins = 10
  )
}


## ----interaction-map-plot, fig.width=7.5, fig.height=5.6, out.width="100%", echo=1----
add_map <- residual_map(additive)
map_scale <- scale_fill_gradient2("Mean residual", limits = c(-4, 4),
                                  low = "#2166AC", high = "#B2182B")
add_map + map_scale + coord_fixed() + labs(title = NULL, subtitle = NULL)


## ----interaction-refit, dependson="interaction-map-plot", fig.width=12, fig.height=4.2, out.width="89%", fig.align="center", echo=1:2----
with_interaction <- update(additive, . ~ . + ti(x, z))
joint_map <- residual_map(with_interaction)
(add_map + labs(title = "Separate smooths")) +
  (joint_map + labs(title = "With the interaction")) +
  plot_layout(guides = "collect") &
  map_scale & coord_fixed() & labs(subtitle = NULL)


## ----birds-1, echo = FALSE----------------------------------------------------
larks <- read_csv(here("data", "larks.csv"), col_types = "ccdddd") |>
  mutate(crestlark = factor(crestlark), e = x / 1000, n = y / 1000)


## ----birds-gam-1--------------------------------------------------------------
crest <- gam(crestlark ~ s(e, n, k = 100),
             data = larks, family = binomial,
             method = "REML")


## ----lark-deviance, fig.show = "hide"-----------------------------------------
lark_dev <- residuals_linpred_plot(
  crest, type = "deviance"
)


## ----lark-deviance-plot, echo = FALSE, fig.width = 8, fig.height = 4.7, out.width = "100%"----
lark_dev + labs(title = NULL, subtitle = NULL, x = "Fitted log odds of presence")


## ----lark-quantile, fig.width = 8.6, fig.height = 4.2, out.width = "100%", echo = 1----
lark_q <- residuals_linpred_plot(
  crest, type = "quantile", seed = 42
)
lark_q +
  labs(title = NULL, subtitle = NULL, x = "Fitted log odds of presence")


## ----lark-density, fig.show = "hide"------------------------------------------
lark_heat <-
  scalable_residuals_linpred_plot(
    crest, type = "quantile", seed = 42
  )


## ----lark-density-plot, echo = FALSE, fig.width = 9, fig.height = 4.4, out.width = "100%"----
lark_heat + labs(title = NULL, subtitle = NULL, x = "Fitted log odds of presence")


## ----lark-map-----------------------------------------------------------------
lark_map <- function(seed) {
  scalable_residuals_covariate_plot(
    crest, type = "quantile", seed = seed,
    covariates = character(),
    pairs = list(c("e", "n")),
    bins = c(14, 28), min_n = 12
  )
}


## ----lark-signs, echo = FALSE-------------------------------------------------
maps <- lark_map(42) + lark_map(99)
change <- sign(maps[[1]]$data$value) != sign(maps[[2]]$data$value)


## ----lark-map-plot, fig.width = 9, fig.height = 6.8, out.width = "100%", echo = FALSE----
maps[[1]] <- maps[[1]] + labs(title = "Seed 42")
maps[[2]] <- maps[[2]] + labs(title = "Seed 99")
maps + plot_layout(guides = "collect") &
  coord_fixed() &
  labs(subtitle = NULL, x = "Easting (km)", y = "Northing (km)") &
  scale_fill_gradient2(name = "Mean residual", limits = c(-0.6, 0.6),
    low = "#2166AC", high = "#B2182B", na.value = "transparent") &
  theme(legend.position = "bottom")


## ----setup-shrinkage-example--------------------------------------------------
## an example of automatic model selection via null space penalization
n <- 200
dat <- data_sim("eg1", n = n, scale = .15, dist = "poisson", seed = 3) ## simulate data
set.seed(21)
dat <- dat %>% mutate(x4 = runif(n, 0, 1), x5 = runif(n, 0, 1),
                      f4 = rep(0, n), f5 = rep(0, n))   ## spurious

## ----shrinkage-example-model-fit, echo = TRUE---------------------------------
b <- gam(y ~ s(x0) + s(x1) + s(x2) + s(x3) +
             s(x4) + s(x5),
         data = dat, family = poisson, method = "REML",
         select = TRUE)


## ----shrinkage-example-truth, echo = FALSE, dependson=-1----------------------
#| fig-align: center
p1 <- ggplot(dat, aes(x = x0, y = f0)) + geom_line()
p2 <- ggplot(dat, aes(x = x1, y = f1)) + geom_line()
p3 <- ggplot(dat, aes(x = x2, y = f2)) + geom_line()
p4 <- ggplot(dat, aes(x = x3, y = f3)) + geom_line()
p5 <- ggplot(dat, aes(x = x4, y = f4)) + geom_line()
p6 <- ggplot(dat, aes(x = x5, y = f5)) + geom_line()
#plot_grid(p1, p2, p3, p4, p5, p6, ncol = 3, align = "vh", labels = paste0("x", 1:6))
p1 + p2 + p3 + p4 + p5 + p6 +
  plot_layout(ncol = 3) +
  plot_annotation(tag_levels = "1", tag_prefix = "x")


## ----shrinkage-example-summary, dependson=-1----------------------------------
summary(b)


## ----shrinkage-example-plot, out.width = "95%", dependson=-1------------------
#| fig-align: center
draw(b, scales = "fixed")


## ----ozone-temperature-models-------------------------------------------------
ozone_data <- read_csv(here("data", "ozone.csv"))

ozone_line <- gam(O3 ~ temp + s(ibh) + s(ibt),
                  data = ozone_data, method = "ML")

ozone_smooth <- update(ozone_line, . ~ s(temp) + s(ibh) + s(ibt))


## ----ozone-pearson, fig.width=13, fig.height=3.6, out.width="90%", fig.align="center", echo=1:2----
ozone_p1 <- residuals_covariate_plot(ozone_line, "temp", type = "pearson")
ozone_p2 <- residuals_covariate_plot(ozone_smooth, "temp", type = "pearson")
(ozone_p1 + labs(title = "Linear temperature effect", subtitle = NULL,
                 x = "Air temperature (°F)")) +
  (ozone_p2 + labs(title = "Smooth temperature effect", subtitle = NULL,
                   x = "Air temperature (°F)")) &
  coord_cartesian(ylim = c(-14, 14))


## ----ozone-spread, fig.width=13, fig.height=3.6, out.width="93%", fig.align="center", echo=1:3----
ozone_tw <- update(ozone_smooth, family = tw(link = "log"))
ozone_q1 <- residuals_covariate_plot(ozone_smooth, "temp", type = "quantile")
ozone_q2 <- residuals_covariate_plot(ozone_tw, "temp", type = "quantile")
(ozone_q1 + labs(title = "Gaussian", subtitle = NULL, x = "Air temperature (°F)")) +
  (ozone_q2 + labs(title = "Tweedie", subtitle = NULL, x = "Air temperature (°F)")) &
  coord_cartesian(ylim = c(-3.3, 3.3))


## ----ozone-weather, fig.width=13, fig.height=3.7, out.width="90%", fig.align="center", echo=1----
ozone_weather <- residuals_covariate_plot(ozone_tw, c("humidity", "dpg"),
                                          data = ozone_data, type = "pearson")
ozone_weather[[1]] <- ozone_weather[[1]] +
  labs(title = NULL, subtitle = NULL, x = "Relative humidity (%)")
ozone_weather[[2]] <- ozone_weather[[2]] +
  labs(title = NULL, subtitle = NULL, x = "Daggett pressure gradient")
ozone_weather


## ----ozone-selection----------------------------------------------------------
ozone_select <- update(ozone_tw, select = TRUE)
ozone_full <- update(ozone_select, . ~ . + s(humidity) + s(dpg))


## ----ozone-selection-three----------------------------------------------------
edf(ozone_select)


## ----ozone-selection-five-----------------------------------------------------
edf(ozone_full)


## ----ozone-concurvity---------------------------------------------------------
ozone_pairs <- model_concurvity(ozone_full, type = "estimate", pairwise = TRUE)


## ----ozone-concurvity-plot, fig.width=8.2, fig.height=5.6, out.width="90%", fig.align="center"----
draw(ozone_pairs, title = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


## ----ozone-temperature-concurvity, include=FALSE------------------------------
ozone_concurvity <- concurvity(ozone_full, full = FALSE)
temp_overlap <- map_dbl(ozone_concurvity, function(m) m["s(temp)", "s(ibt)"])


## ----cross-validated, echo = FALSE--------------------------------------------
#| fig-align: center
knitr::include_graphics("resources/cross-validated.png")


## ----load-galveston-----------------------------------------------------------
galveston <- read_csv(here::here("data", "galveston.csv")) |>
    mutate(datetime = as.POSIXct(paste(DATE, TIME),
                                 format = "%m/%d/%y %H:%M", tz = "CST6CDT"),
           STATION_ID = factor(STATION_ID),
           DoY = as.numeric(format(datetime, format = "%j")),
           ToD = as.numeric(format(datetime, format = "%H")) +
               (as.numeric(format(datetime, format = "%M")) / 60))
galveston


## ----galveston-full-model-----------------------------------------------------
knots <- list(DoY = c(0.5, 366.5))
m <- bam(MEASUREMENT ~
             s(ToD, k = 10) +
             s(DoY, k = 12, bs = "cc") +
             s(YEAR, k = 30) +
             s(LONGITUDE, LATITUDE, k = 100, bs = "ds", m = c(1, 0.5)) +
             ti(DoY, YEAR, bs = c("cc", "tp"), k = c(12, 15)) +
             ti(LONGITUDE, LATITUDE, ToD, d = c(2,1), bs = c("ds", "tp"),
                m = list(c(1, 0.5), NA), k = c(20, 10)) +
             ti(LONGITUDE, LATITUDE, DoY, d = c(2,1), bs = c("ds", "cc"),
                m = list(c(1, 0.5), NA), k = c(25, 12)) +
             ti(LONGITUDE, LATITUDE, YEAR, d = c(2,1), bs = c("ds", "tp"),
                m = list(c(1, 0.5), NA), k = c(25, 15)),
         data = galveston, method = "fREML", knots = knots,
         nthreads = c(6, 1), discrete = FALSE)


## ----galveston-simple-model---------------------------------------------------
m.sub <- bam(MEASUREMENT ~
             s(ToD, k = 10) +
             s(DoY, k = 12, bs = "cc") +
             s(YEAR, k = 30) +
             s(LONGITUDE, LATITUDE, k = 100, bs = "ds", m = c(1, 0.5)) +
             ti(DoY, YEAR, bs = c("cc", "tp"), k = c(12, 15)),
         data = galveston, method = "fREML", knots = knots,
         nthreads = c(4, 1), discrete = TRUE)


## ----galveston-compare-models-aic---------------------------------------------
AIC(m, m.sub)


## ----galveston-compare-models-anova-------------------------------------------
anova(m, m.sub, test = "F")


## ----galveston-full-model-summary---------------------------------------------
summary(m)


## ----galveston-full-model-plot, fig.height = 5.5------------------------------
#| fig-align: center
plot(m, pages = 1, scheme = 2, shade = TRUE)


## ----galveston-full-model-draw, fig.height = 14, fig.width = 1.777777*14, out.width = "90%"----
#| fig-align: center
draw(m, scales = "free", rug = FALSE, n = 50) +  plot_layout(widths = 1) &
  theme(strip.text.x = element_text(size = 8))


## ----galveston-full-predict---------------------------------------------------
pdata <- data_slice(m, ToD = 12, DoY = 180,
                    YEAR = evenly(YEAR, by = 1),
                    LONGITUDE = evenly(LONGITUDE, n = 50),
                    LATITUDE  = evenly(LATITUDE, n = 50))
fv <- fitted_values(m, data = pdata)
# set fitted values to NA for grid points that are too far from the data
ind <- too_far(pdata$LONGITUDE, pdata$LATITUDE,
               galveston$LONGITUDE, galveston$LATITUDE, dist = 0.1)
fv <- fv |>
  mutate(.fitted = if_else(ind, NA_real_, .fitted))


## ----galveston-full-predict-plot, fig.show = "hide", fig.height = 10, fig.width = 1.777777*10----
plt <- ggplot(fv, aes(x = LONGITUDE, y = LATITUDE)) +
    geom_raster(aes(fill = .fitted)) + facet_wrap(~ YEAR, ncol = 12) +
    scale_fill_viridis_c(name = expression(degree*C), option = "plasma",
      na.value = "transparent") +
    coord_quickmap() +
    scale_x_continuous(guide = guide_axis(n.dodge = 2,
                                          check.overlap = TRUE)) +
    theme(legend.position = "top")
plt




## ----galveston-animation, echo = FALSE, results = "hide"----------------------
p <- ggplot(fv, aes(x = LONGITUDE, y = LATITUDE, frame = YEAR)) +
    geom_raster(aes(fill = .fitted)) +
    scale_fill_viridis_c(name = expression(degree*C), option = "plasma",
      na.value = "transparent") +
    coord_quickmap() +
    theme(legend.position = "right") +
    labs(x = "Longitude", y = "Latitude")

anim <- p + transition_time(YEAR) +
    ggtitle("Year {round(frame_time, 0)}")

anim <- animate(anim,
                nframes = 200, height = anim_height, width = anim_width,
                res = 100, dev = anim_dev, units = "px")

anim_save("./resources/galveston-animation.gif", anim)


## ----galveston-trends-by-month, fig.show = "hide"-----------------------------
ds <- data_slice(m, ToD = 12, DoY = c(1, 90, 180, 270),
  YEAR = evenly(YEAR, n = 250),
  LONGITUDE = -94.8751, LATITUDE  = 29.50866)
fv <- fitted_values(m, data = ds, scale = "response")

plt2 <- ggplot(fv, aes(x = YEAR, y = .fitted, group = factor(DoY))) +
    geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), fill = "black", alpha = 0.2) +
    geom_line() + facet_wrap(~ DoY, scales = "free_y") +
    labs(x = NULL, y = expression(Temperature ~ (degree * C)))
plt2
