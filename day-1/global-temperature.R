# Fit your first GAM: Northern Hemisphere temperature
# Run one section at a time in the course project.

library("ggplot2")
library("mgcv")

# HadCRUT4.6.0.0 annual Northern Hemisphere series from the Met Office.
# The first two columns give the year and the ensemble median temperature anomaly.
temperature_file <- here::here("data", "hadcrut4-annual.txt")
gtemp <- read.table(temperature_file)[1:2]
names(gtemp) <- c("Year", "Temperature")

# 1. Where does a straight line miss the trend?
# Each point is one year's mean temperature anomaly relative to 1961–1990.
straight_plot <- ggplot(gtemp, aes(x = Year, y = Temperature)) +
  geom_point(colour = "grey45", alpha = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "black", linetype = "dashed") +
  labs(x = "Year", y = "Northern Hemisphere temperature anomaly (°C)")
print(straight_plot)

# 2. Try fitting a Gaussian GAM in the Console. Put a smooth of Year on the
# right-hand side of the formula and use REML to select its smoothness.
# Complete this call, then compare it with the worked fit below.
# m_gtemp <- gam(Temperature ~ ______, data = gtemp, method = "______")

m_gtemp <- gam(Temperature ~ s(Year), data = gtemp, method = "REML")
summary(m_gtemp)

# 3. Add the GAM's fitted mean anomaly for each year to the same plot.
gtemp$fitted_anomaly <- fitted(m_gtemp)
trend_plot <- straight_plot +
  geom_line(data = gtemp, aes(y = fitted_anomaly),
            colour = "#025196", linewidth = 1.1) +
  labs(caption = "Dashed line = linear trend. Blue curve = GAM.")
print(trend_plot)

# How does the fitted trend change from 1940 to 1970, and from 1970 to 2020?
# What would the straight line lead you to say about warming in those periods?
