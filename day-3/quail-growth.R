# Growth of Japanese quail
# How does the T4 minus control difference in mean body mass change with age?
# Data: Sarraude et al. (2020), https://doi.org/10.5281/zenodo.3741711

library("mgcv")
library("ggplot2")
library("gratia")
library("dplyr")
library("marginaleffects")

# Use the course copy when running from the project root.
data_file <- "data/quail-growth.csv"
if (!file.exists(data_file)) {
  data_file <- "https://gavinsimpson.github.io/physalia-gam-course/data/quail-growth.csv"
}
quail <- read.csv(data_file) |>
  rename(treatment = group) |>
  mutate(treatment = factor(treatment, levels = c("CO", "T3", "T4", "T3T4")),
         sex = factor(sex, levels = c("F", "M"), labels = c("Female", "Male")))

# Look at individual birds ----------------------------------------------------
# Each line joins weights from one bird. CO is the saline control.
p_birds <- ggplot(quail, aes(day, mass, group = eggID)) +
  geom_line(alpha = 0.55) +
  facet_grid(sex ~ treatment) +
  labs(x = "Days since hatching", y = "Body mass (g)")
print(p_birds)

# Fit a curve for each treatment ---------------------------------------------
# The by smooths are centred. The treatment coefficients allow different
# levels as well as different shapes. Keep the same sex adjustment throughout.
m_by <- gam(
  mass ~ treatment + s(day, by = treatment, k = 8) +
    s(day, sex, bs = "sz", k = 5),
  data = quail, family = Gamma(link = "log"), method = "REML"
)

grid <- expand.grid(day = 0:78, treatment = levels(quail$treatment), sex = "Female")
grid$mass_g <- predict(m_by, newdata = grid, type = "response")
p_curves <- ggplot(grid, aes(day, mass_g, colour = treatment)) +
  geom_line(linewidth = 1) +
  labs(x = "Days since hatching", y = "Fitted mean mass, females (g)",
       colour = "Treatment")
print(p_curves)

# Use the control as the reference -------------------------------------------
# With CO first, s(day) gives its smooth. Each other treatment has an offset
# and a smooth difference from CO on the log scale.
quail$treatment_ref <- ordered(quail$treatment, levels = levels(quail$treatment))
contrasts(quail$treatment_ref) <- "contr.treatment"
m_ref <- gam(
  mass ~ treatment_ref + s(day, k = 8) + s(day, by = treatment_ref, k = 8) +
    s(day, sex, bs = "sz", k = 5),
  data = quail, family = Gamma(link = "log"), method = "REML"
)

print(smooths(m_ref))
p_t4_smooth <- draw(m_ref, select = "s(day):treatment_refT4")
print(p_t4_smooth)
# Where this smooth crosses zero, the parametric T4 offset still contributes.

# Use the average treatment curve as the reference ---------------------------
# The sz term includes treatment offsets. Its four departures sum to zero at
# each age on the log scale, giving each treatment equal weight.
m_sz <- gam(
  mass ~ s(day, k = 8) + s(day, treatment, bs = "sz", k = 8) +
    s(day, sex, bs = "sz", k = 5),
  data = quail, family = Gamma(link = "log"), method = "REML"
)

day21 <- subset(grid, day == 21, select = c(day, treatment, sex))
terms21 <- predict(m_sz, newdata = day21, type = "terms")
deviation <- terms21[, "s(day,treatment)"]
print(data.frame(treatment = day21$treatment, log_mass_deviation = round(deviation, 3)))
print(round(sum(deviation), 6))

# How many grams separate T4 and control? -------------------------------------
# Undo the log link for each full fitted mean, then subtract in grams.
day21$mean_g <- predict(m_sz, newdata = day21, type = "response")
print(day21[, c("treatment", "mean_g")])
print(with(day21, mean_g[treatment == "T4"] - mean_g[treatment == "CO"]))

# comparisons() subtracts the first treatment's prediction from the second's
# and accounts for their covariance. Hold sex fixed and repeat at every age.
t4_minus_control <- comparisons(
  m_sz, variables = list(treatment = c("CO", "T4")),
  newdata = subset(grid, treatment == "CO", select = c(day, treatment, sex)),
  type = "response"
) |> as.data.frame()
print(subset(t4_minus_control, day %in% c(21, 45),
             select = c(day, estimate, conf.low, conf.high)))

p_contrast <- ggplot(t4_minus_control, aes(day, estimate)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              fill = "#56B4E9", alpha = 0.35) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(colour = "#005A82", linewidth = 1) +
  labs(x = "Days since hatching", y = "T4 minus control mean mass, females (g)")
print(p_contrast)
# T4 females are about 14 g lighter on average at day 21 and 28 g at day 45.
# The 95% pointwise intervals assume independent weights. Day 4 accounts for
# repeated measurements on the same bird in a hierarchical GAM.
