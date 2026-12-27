#!/usr/bin/env Rscript
# Script: fig11_method_comparison.R
# Objective: Draw Fig. 11, boxplots of the statistics of five methods against in-situ LST at the sites where Landsat performs better than or similar to MODIS.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: source_data/fig11_method_comparison.csv
# Outputs: outputs/fig11_method_comparison.png
# Usage: Rscript scripts/figures/fig11_method_comparison.R
# Dependencies: base R

source(file.path(dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)), "figure_utils.R"))

METHODS       <- c("estarfm", "ubestarfm", "ubestarfm_fine", "long", "tsharp")
METHOD_LABELS <- expression("ESTARFM", "ubESTARFM", "ubESTARFM"["fine"], "Long's method", "TsHARP")
METRIC_TITLES <- c(bias = "Bias (K)", ubrmse = "ubRMSE (K)", r = "R")
PANEL_LIMITS  <- list(bias = c(0, 5), ubrmse = c(1.5, 5), r = c(0.89, 1))

# Landsat agrees better with the towers than MODIS at the first three sites,
# and better or similarly at all six.
three_sites <- c("CumberlandPlain", "WombatStateForest", "Yanco")
site_groups <- list(
  "3 sites" = three_sites,
  "6 sites" = c(three_sites, "Gingin", "Tumbarumba", "Whroo")
)

statistics        <- read.csv(source_data_path("fig11_method_comparison.csv"))
statistics$method <- factor(statistics$method, levels = METHODS)

save_png("fig11_method_comparison.png", width = 2100, height = 860, res = 144, pointsize = 10, draw = function() {
  set_panel_layout(2, 3, outer = c(3, 3.6, 2.6, 0.5), inner = c(0.6, 3.2, 2, 0.8))
  letter_index <- 0

  for (group in names(site_groups)) {
    rows <- statistics[statistics$sitename %in% site_groups[[group]], ]

    for (metric in names(PANEL_LIMITS)) {
      boxplot(
        rows[[metric]] ~ rows$method,
        col      = product_colour(METHODS, alpha = 0.7),
        ylim     = PANEL_LIMITS[[metric]],
        xaxt     = "n",
        xlab     = "",
        ylab     = "",
        cex.axis = 1.4
      )
      letter_index <- letter_index + 1
      mtext(paste0("(", letters[letter_index], ")"), side = 3, line = 0.2, adj = 0, cex = 1.4)

      if (metric == "bias") {
        abline(h = 0, lty = "dashed")
        mtext(group, side = 2, line = 3, cex = 1.7)
      }

      if (group == "3 sites") {
        mtext(METRIC_TITLES[metric], side = 3, line = 1.2, cex = 1.7)
      }
    }
  }

  par(fig = c(0, 1, 0, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE)
  plot.new()
  legend("bottom", legend = METHOD_LABELS, fill = product_colour(METHODS, alpha = 0.7), horiz = TRUE, bty = "n", cex = 1.5)
})
