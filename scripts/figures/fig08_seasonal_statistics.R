#!/usr/bin/env Rscript
# Script: fig08_seasonal_statistics.R
# Objective: Draw Fig. 8, seasonal boxplots of bias, ubRMSE and R of MODIS, ESTARFM and ubESTARFM LST against in-situ LST.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: source_data/fig05_fig09_validation_fused_modis.csv, source_data/training_dates.csv, source_data/study_sites.csv
# Outputs: outputs/fig08_seasonal_statistics.png
# Usage: Rscript scripts/figures/fig08_seasonal_statistics.R
# Dependencies: base R

source(file.path(dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)), "figure_utils.R"))

PRODUCTS      <- c("modis", "estarfm", "ubestarfm")
PRODUCT_NAMES <- c("MODIS", "ESTARFM", "ubESTARFM")
SEASONS       <- list(Spring = 9:11, Summer = c(12, 1, 2), Autumn = 3:5, Winter = 6:8)
PANEL_LIMITS  <- list(bias = c(-5, 10), ubrmse = c(0, 5), r = c(0.5, 1))
METRIC_TITLES <- c(bias = "Bias (K)", ubrmse = "ubRMSE (K)", r = "R")

records       <- select_evaluation_records(read_fused_validation())
records$month <- as.integer(format(records$time, "%m"))
sites         <- read_sites()

# Statistics of every site and product in one season, rounded to two decimals
# as in the tables of the paper: an array of site, product and metric.
season_statistics <- function(months) {
  values <- array(
    NA_real_,
    dim      = c(nrow(sites), length(PRODUCTS), 3),
    dimnames = list(sites$sitename, PRODUCTS, names(PANEL_LIMITS))
  )

  for (site in sites$sitename) {
    rows <- records[records$sitename == site & records$month %in% months, ]

    for (product in PRODUCTS) {
      values[site, product, ] <- round(calculate_metrics(rows[[product]], rows$in_situ), 2)
    }
  }

  values
}

save_png("fig08_seasonal_statistics.png", width = 1900, height = 1750, res = 144, pointsize = 10, draw = function() {
  set_panel_layout(4, 3, outer = c(0.5, 4, 3, 0.5), inner = c(2.4, 3.4, 0.8, 0.8))

  for (season in names(SEASONS)) {
    values <- season_statistics(SEASONS[[season]])

    for (metric in names(PANEL_LIMITS)) {
      boxplot(
        values[, , metric],
        col      = product_colour(PRODUCTS, alpha = 0.7),
        xaxt     = "n",
        ylim     = PANEL_LIMITS[[metric]],
        cex.axis = 1.4
      )
      # A negative gap keeps all three names, which R would drop when they are close.
      axis(1, at = seq_along(PRODUCTS), labels = PRODUCT_NAMES, cex.axis = 1.4, gap.axis = -1)

      if (metric == "bias") {
        abline(h = 0, lty = "dashed")
        mtext(season, side = 2, line = 3.4, cex = 1.8)
      }

      if (season == "Spring") {
        mtext(METRIC_TITLES[metric], side = 3, line = 1, cex = 1.8)
      }
    }
  }
})
