# Growth curves for individual quail
# How do repeated weighings change the T4 minus control difference in mean mass?
# Data from Sarraude et al. (2020), CC BY 4.0
# https://doi.org/10.5281/zenodo.3741711

library("mgcv")
library("dplyr")
library("ggplot2")
library("marginaleffects")

# Count birds and weighings ----
data_file <- "data/quail-growth.csv"
if (!file.exists(data_file)) {
  data_file <- "https://gavinsimpson.github.io/physalia-gam-course/data/quail-growth.csv"
}

quail <- read.csv(data_file) |>
  rename(treatment = group) |>
  mutate(
    treatment = factor(treatment, levels = c("CO", "T3", "T4", "T3T4")),
    sex = factor(sex, levels = c("F", "M"), labels = c("Female", "Male")),
    eggID = factor(eggID)
  )

# Treatment was assigned to each egg. Repeated weighings share a bird ID.
quail |>
  filter(sex == "Female") |>
  group_by(treatment) |>
  summarise(birds = n_distinct(eggID), weighings = n()) |>
  print()

# Add a smooth for each bird ----
# The Day 3 formula has a common age smooth and departures by treatment and sex.
m_day3 <- bam(
  mass ~ s(day, k = 8) + s(day, treatment, bs = "sz", k = 8) +
    s(day, sex, bs = "sz", k = 5),
  data = quail, family = Gamma(link = "log"), method = "fREML", discrete = TRUE
)

# The fs term lets each bird depart from its treatment and sex curve.
# The birds share smoothing parameters and their deviations shrink towards zero.
m_bird <- update(m_day3, . ~ . + s(day, eggID, bs = "fs", k = 4))
print(formula(m_bird))

# Compare control females with their shared curve ----
controls <- filter(quail, treatment == "CO", sex == "Female")
controls$bird_g <- predict(m_bird, newdata = controls, type = "response")
controls$shared_g <- predict(
  m_bird, newdata = controls, type = "response", exclude = "s(day,eggID)"
)

# The dashed line sets the bird deviation to zero. The solid lines include it.
bird_plot <- ggplot(controls, aes(day)) +
  geom_point(aes(y = mass, colour = eggID)) +
  geom_line(aes(y = bird_g, colour = eggID)) +
  geom_line(
    data = distinct(controls, day, shared_g), aes(y = shared_g),
    linetype = "dashed", linewidth = 1
  ) +
  labs(x = "Days since hatching", y = "Body mass (g)", colour = "Bird ID")
print(bird_plot)

# Revisit T4 minus control in grams ----
# Use the same sex and age for both treatments. Supply a valid bird ID to
# predict from the hierarchical model, then exclude the bird-specific term.
grid <- data.frame(
  day = 0:78, sex = controls$sex[1], treatment = controls$treatment[1],
  eggID = controls$eggID[1]
)

mass_contrast <- function(model, ...) {
  comparisons(
    model, newdata = grid, type = "response",
    variables = list(treatment = c("CO", "T4")), ...
  ) |>
    as.data.frame()
}

contrasts_g <- bind_rows(
  "Day 3" = mass_contrast(m_day3),
  "With bird smooths" = mass_contrast(m_bird, exclude = "s(day,eggID)"),
  .id = "model"
)

contrasts_g |>
  filter(day %in% c(21, 45)) |>
  select(day, model, estimate, conf.low, conf.high) |>
  arrange(day, model) |>
  print()

contrasts_g |>
  filter(day == 21) |>
  transmute(model, width_g = conf.high - conf.low) |>
  print()

# Compare the 95% pointwise intervals at day 45. Which interval includes zero?
contrast_plot <- ggplot(contrasts_g, aes(day, estimate)) +
  geom_ribbon(
    aes(ymin = conf.low, ymax = conf.high), fill = "#56B4E9", alpha = 0.35
  ) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(colour = "#005A82", linewidth = 1) +
  facet_wrap(~ model, nrow = 1) +
  labs(x = "Days since hatching", y = "T4 minus control mean mass, females (g)")
print(contrast_plot)
