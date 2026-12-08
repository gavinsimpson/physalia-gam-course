library("ggplot2")
library("patchwork")

cubic_spline_plots <- function() {
  breaks <- 0:4
  knots <- breaks[-c(1L, length(breaks))]
  intervals <- seq_len(length(breaks) - 1L)
  x <- rep(breaks[intervals], each = 12L) + seq(0.035, 0.965, length.out = 12L)
  noise <- withr::with_seed(134, rnorm(length(x), sd = 0.2))
  y <- 0.5 + 0.55 * x + 0.8 * sin(2.7 * x - 0.5) + noise
  observations <- data.frame(x = x, y = y)

  # Fit a separate cubic by least squares within each interval.
  interval <- findInterval(x, breaks)
  local_x <- x - breaks[interval]
  local_basis <- cbind(a = 1, b = local_x, c = local_x^2, d = local_x^3)
  independent <- t(vapply(
    intervals,
    function(j) {
      rows <- interval == j
      lm.fit(local_basis[rows, ], y[rows])$coefficients
    },
    numeric(4L)
  ))

  # Fit one spline to all the observations. Each added term (x - knot)_+^3
  # has zero value, slope and second derivative at its knot.
  knot_basis <- vapply(
    knots,
    function(knot) pmax(x - knot, 0)^3,
    numeric(length(x))
  )
  spline_coef <- lm.fit(cbind(1, x, x^2, x^3, knot_basis), y)$coefficients

  # Evaluate each polynomial in local coordinates t = x - left endpoint.
  evaluate_cubic <- function(coef, t) {
    a <- coef[["a"]]
    b <- coef[["b"]]
    c <- coef[["c"]]
    d <- coef[["d"]]
    data.frame(
      value = a + b * t + c * t^2 + d * t^3,
      slope = b + 2 * c * t + 3 * d * t^2,
      second = 2 * c + 6 * d * t
    )
  }

  # Recover the local polynomials. Each knot term changes the cubic
  # coefficient by its fitted weight. The first piece starts at x = 0.
  joined <- cbind(a = 0, b = 0, c = 0, d = cumsum(spline_coef[-(1:3)]))
  joined[1L, 1:3] <- spline_coef[1:3]
  # Propagate the matching value, slope and second derivative.
  # The incoming piece has p(0) = a, p'(0) = b and p''(0) = 2c.
  for (j in seq_along(knots)) {
    h <- breaks[j + 1L] - breaks[j]
    at_knot <- evaluate_cubic(joined[j, ], h)
    joined[j + 1L, 1:3] <- c(at_knot$value, at_knot$slope, at_knot$second / 2)
  }

  sample_pieces <- function(coefficients) {
    pieces <- lapply(seq_len(nrow(coefficients)), function(j) {
      x <- seq(breaks[j], breaks[j + 1L], length.out = 201L)
      data.frame(
        x = x,
        piece = factor(j, levels = seq_len(nrow(coefficients))),
        evaluate_cubic(coefficients[j, ], x - breaks[j])
      )
    })
    do.call(rbind, pieces)
  }

  independent_curves <- sample_pieces(independent)
  joined_curves <- sample_pieces(joined)
  value_limits <- range(
    observations$y,
    independent_curves$value,
    joined_curves$value
  )

  plot_pieces <- function(curves, quantity, matched = TRUE) {
    endpoints <- curves[curves$x %in% knots, ]
    panel <- ggplot(curves, aes(x, .data[[quantity]])) +
      geom_vline(
        xintercept = knots,
        linetype = "dashed",
        colour = "#83909F",
        linewidth = 0.45
      )
    if (quantity == "value") {
      panel <- panel +
        geom_point(
          data = observations,
          aes(x, y),
          inherit.aes = FALSE,
          colour = "#586675",
          alpha = 0.65,
          size = 2
        )
    }
    panel <- panel +
      geom_line(aes(colour = piece), linewidth = 1.3) +
      scale_colour_manual(
        name = "Cubic piece",
        # Okabe-Ito blue, vermilion, bluish green, and reddish purple.
        values = c("#0072B2", "#D55E00", "#009E73", "#CC79A7"),
        labels = expression(p[1], p[2], p[3], p[4])
      ) +
      scale_x_continuous(
        breaks = breaks,
        labels = expression(0, kappa[1], kappa[2], kappa[3], 4),
        expand = expansion(mult = 0.04)
      ) +
      labs(x = "x") +
      theme_minimal(base_size = 16, base_family = "Fira Sans") +
      theme(
        panel.background = element_rect(fill = "#F6F8FB", colour = NA),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#E0E6ED", linewidth = 0.35),
        panel.grid.minor = element_blank(),
        axis.text = element_text(colour = "#364356"),
        axis.title.y = element_text(margin = margin(r = 8)),
        plot.title = element_text(face = "bold", size = 18),
        plot.subtitle = element_text(
          colour = "#364356",
          margin = margin(b = 8)
        ),
        plot.margin = margin(8, 11, 8, 11)
      )

    if (matched) {
      endpoints <- endpoints[!duplicated(endpoints$x), ]
      panel +
        geom_point(
          data = endpoints,
          shape = 21,
          fill = "white",
          colour = "#202B3A",
          size = 3.4,
          stroke = 0.8
        )
    } else {
      panel +
        geom_point(
          data = endpoints,
          aes(colour = piece),
          shape = 21,
          fill = "white",
          size = 3.4,
          stroke = 0.8,
          show.legend = FALSE
        )
    }
  }

  pieces <- plot_pieces(independent_curves, "value", matched = FALSE) +
    coord_cartesian(ylim = value_limits) +
    labs(
      title = "Independent cubic fits",
      subtitle = expression(
        p[j](x) == a[j] + b[j] * x + c[j] * x^2 + d[j] * x^3
      ),
      y = "Response"
    )
  spline <- plot_pieces(joined_curves, "value") +
    coord_cartesian(ylim = value_limits) +
    labs(
      title = "Joint cubic spline fit",
      subtitle = expression(p[j](kappa[j]) == p[j + 1](kappa[j])),
      y = "Response"
    )
  slope <- plot_pieces(joined_curves, "slope") +
    labs(
      title = "Matching slopes",
      subtitle = expression(
        {
          p[j] * minute
        }(kappa[j]) ==
          {
            p[j + 1] * minute
          }(kappa[j])
      ),
      y = "First derivative"
    )
  second <- plot_pieces(joined_curves, "second") +
    labs(
      title = "Matching second derivatives",
      subtitle = expression(
        {
          p[j] * second
        }(kappa[j]) ==
          {
            p[j + 1] * second
          }(kappa[j])
      ),
      y = "Second derivative"
    )

  pair <- function(left, right) {
    wrap_plots(left, right, ncol = 2, guides = "collect") &
      theme(legend.position = "bottom")
  }

  list(fits = pair(pieces, spline), derivatives = pair(slope, second))
}
