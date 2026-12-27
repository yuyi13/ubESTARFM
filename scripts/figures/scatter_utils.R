#!/usr/bin/env Rscript
# Script: scatter_utils.R
# Objective: Draw the scatter panel shared by Figs 4, 5 and 7.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: None; sourced after figure_utils.R.
# Outputs: Helper functions only.
# Usage: source(file.path(get_script_dir(), "scatter_utils.R"))
# Dependencies: base R

LST_LIMITS <- c(270, 330)

# Compose the text lines of one legend: name, optional metrics, fitted line.
legend_lines <- function(name, estimate, reference, fit, show_metrics) {
  metrics <- calculate_metrics(estimate, reference)
  text    <- name

  if (show_metrics) {
    text <- c(
      text,
      sprintf("Bias = %.2f", metrics["bias"]),
      sprintf("ubRMSE = %.2f", metrics["ubrmse"])
    )
  }

  c(text, format_line(fit))
}

# Draw one site: two products against a reference, the 1:1 line, the fitted
# lines and the two legends. "upper" is the product of the legend at the upper
# left, "lower" that of the legend at the lower right.
draw_scatter_panel <- function(
  reference,
  upper,
  lower,
  upper_product,
  lower_product,
  upper_name,
  lower_name,
  line_colours,
  title,
  show_metrics,
  draw_first,
  point_size = 1.1
) {
  upper_colour <- product_colour(upper_product)
  lower_colour <- product_colour(lower_product)

  plot(
    NA,
    xlim     = LST_LIMITS,
    ylim     = LST_LIMITS,
    xlab     = "",
    ylab     = "",
    cex.axis = 1.4
  )

  draw_upper <- function() {
    points(reference, upper, pch = 17, col = upper_colour, cex = point_size)
  }
  draw_lower <- function() {
    points(reference, lower, pch = 19, col = lower_colour, cex = point_size)
  }

  # The product drawn last lies on top, as in the published figure.
  if (draw_first == "upper") {
    draw_upper()
    draw_lower()
  } else {
    draw_lower()
    draw_upper()
  }

  abline(a = 0, b = 1)
  upper_fit <- lm(upper ~ reference)
  lower_fit <- lm(lower ~ reference)
  draw_fitted_line(upper_fit, reference, line_colours[1])
  draw_fitted_line(lower_fit, reference, line_colours[2])

  # The heading stands above the panel, clear of the observations.
  mtext(paste0(title, " (Sample number: ", length(reference), ")"), side = 3, line = 0.3, adj = 0, cex = 1.25)

  upper_lines <- legend_lines(upper_name, upper, reference, upper_fit, show_metrics)
  lower_lines <- legend_lines(lower_name, lower, reference, lower_fit, show_metrics)

  legend(
    "topleft",
    legend = upper_lines,
    cex    = 1.25,
    bg     = "white",
    pch    = c(17, rep(NA, length(upper_lines) - 1)),
    col    = upper_colour
  )
  legend(
    "bottomright",
    legend = lower_lines,
    cex    = 1.25,
    bg     = "white",
    pch    = c(19, rep(NA, length(lower_lines) - 1)),
    col    = lower_colour
  )
}
