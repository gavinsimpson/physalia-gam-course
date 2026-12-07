library("mgcv")
library("tibble")
# library("mgcvUtils")
library("gratia")
library("dplyr")
library("readr")
library("ggplot2")
library("patchwork")
library("ggokabeito")

set.seed(321)
n <- 100
time <- 1:n
xt <- time/n
Y <- (1280 * xt^4) * (1- xt)^4
y <- as.numeric(
  Y + arima.sim(list(ar = 0.3713), n = n)
)
df <- tibble(y = y, time = time, f = Y)

# plot
plt <- ggplot(df, aes(x = time, y = y)) +
  geom_point() +
  geom_line(aes(y = f),
            col = "steelblue", lwd = 2)
plt

# standard fits assuming data are independent
m_reml <- gam(y ~ s(time, k = 20), data = df,
              method = "REML")
# use GCV
m_gcv <- gam(y ~ s(time, k = 20), data = df)

# basis size --- test fails for REML
withr::with_seed(20260303, k.check(m_reml))
withr::with_seed(20260303, k.check(m_gcv))

# fitted values
fv_reml <- fitted_values(m_reml)
fv_gcv <- fitted_values(m_gcv)

# plot
gam_plt <- plt + geom_line(
  data = fv_reml,
  aes(x = time, y = .fitted),
  col = "red",
  linewidth = 1.5
) +
  geom_line(
    data = fv_gcv,
    aes(x = time, y = .fitted),
    col = "darkgreen",
  linewidth = 1.5
  )
gam_plt

# Setup neighbourhood stuff
nei <- list()
start <- pmax(1, (1:100) - 5)
end <- pmin(100, (0:99) + 5)
nt <- lapply(1:100, \(x) start[x]:end[x])
nei$a <- unlist(nt)
nei$ma <- cumsum(lapply(nt, length))
nei$d <- nei$a
nei$md <- nei$ma

mgcvUtils::vis_nei(nei)

m_ncv <- gam(y ~ s(time, k = 20),
  data = df, method = "NCV",
  nei = nei
)

fv_ncv <- fitted_values(m_ncv)
ncv_plt <- plt +
  geom_ribbon(data = fv_ncv,
    aes(ymin = .lower_ci, ymax = .upper_ci,
      y = NULL),
    alpha = 0.2, fill = "hotpink") +
  geom_line(data = fv_ncv,
    aes(x = time, y = .fitted),
    col = "hotpink", linewidth = 1.5)
ncv_plt

(gam_plt + ggtitle("GAM")) +
  (ncv_plt + ggtitle("NCV")) + plot_layout(ncol = 2, nrow = 1)


# Hadley Centre data set
URL <- "https://bit.ly/hadcrutv4"
# data are year, median of ensemble runs, certain quantiles in remaining cols
# take only cols 1 and 2
gtemp <- read_table(URL, col_types = "nnnnnnnnnnnn", col_names = FALSE) |>
    select(num_range("X", 1:2)) |> setNames(nm = c("Year", "Temperature"))

## Plot
gtemp_plt <- ggplot(gtemp, aes(x = Year, y = Temperature)) +
    #geom_line(alpha = 0.3) + 
    geom_point() +
    labs(x = "Year", y = expression(Temperature ~ degree * C))
gtemp_plt

# Setup neighbourhood stuff
n_had <- nrow(gtemp)
nei_had <- list()
start_had <- pmax(1, (seq_len(n_had)) - 5)
end_had <- pmin(n_had, (seq_len(n_had) - 1) + 5)
nt_had <- lapply(seq_len(n_had), \(x) start_had[x]:end_had[x])
nei_had$a <- unlist(nt_had)
nei_had$ma <- cumsum(lapply(nt_had, length))
nei_had$d <- nei_had$a
nei_had$md <- nei_had$ma

had_reml <- gam(Temperature ~ s(Year, k = 15), data = gtemp, method = "REML")
summary(had_reml)
withr::with_seed(20260303, k.check(had_reml))


had_ncv <- gam(Temperature ~ s(Year, k = 15), data = gtemp, method = "NCV", nei = nei_had)
summary(had_ncv)
withr::with_seed(20260303, k.check(had_ncv))

compare_smooths(had_reml, had_ncv) |>
  draw() +
  scale_fill_okabe_ito() +
  scale_colour_okabe_ito()
