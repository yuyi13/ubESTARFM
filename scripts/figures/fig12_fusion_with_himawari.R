#!/usr/bin/env Rscript
# Script: fig12_fusion_with_himawari.R
# Objective: Reproduce Fig. 12 as printed, the preliminary test of ESTARFM and ubESTARFM with Himawari-8 LST at three sites.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: source_data/fig12_validation_fused_himawari.csv, source_data/training_dates.csv, source_data/fig12_<site>_<product>_<date>.tif
# Outputs: outputs/fig12_fusion_with_himawari.png
# Usage: Rscript scripts/figures/fig12_fusion_with_himawari.R
# Dependencies: terra

source(file.path(dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)), "figure_utils.R"))
source(file.path(get_script_dir(), "map_utils.R"))

# The fused maps of panels (g-l) are the source files with the suffix "_modis".
# README.md states the limitation of this figure.

EXAMPLES <- data.frame(
  site = c("Tumbarumba", "WombatStateForest", "Yanco"),
  name = c("Tumbarumba", "Wombat State Forest", "Yanco"),
  date = c("20181224", "20191118", "20200311")
)
MAP_LIMITS <- c(280, 320)
PRODUCTS   <- c("himawari", "estarfm", "ubestarfm")
ROW_TITLES <- c("Himawari-8", "ESTARFM", "ubESTARFM")

records <- read.csv(source_data_path("fig12_validation_fused_himawari.csv"))
dates   <- read.csv(source_data_path("training_dates.csv"))

# Records of one site without the training dates and without the days on which
# any product differs from the tower by more than 10 K.
select_site_records <- function(site) {
  rows     <- records[records$sitename == site, ]
  training <- substr(rows$time_GMT, 1, 10) %in% dates$date[dates$sitename == site]
  abnormal <- rowSums(abs(rows[, PRODUCTS] - rows$in_situ) > 10) > 0
  rows[!training & !abnormal, ]
}

# Text of one product in the legend of a scatter panel.
product_lines <- function(rows, product, name) {
  metrics <- calculate_metrics(rows[[product]], rows$in_situ)
  c(name, sprintf("ubRMSE = %.2f", metrics["ubrmse"]), sprintf("R = %.2f", metrics["r"]))
}

draw_scatter <- function(rows, letter) {
  plot(NA, xlim = c(270, 330), ylim = c(270, 330), xlab = "", ylab = "", cex.axis = 1.3, mgp = c(3, 0.7, 0))
  points(rows$in_situ, rows$estarfm, pch = 19, col = product_colour("estarfm"), cex = 0.8)
  points(rows$in_situ, rows$himawari, pch = 17, col = product_colour("himawari"), cex = 0.8)
  points(rows$in_situ, rows$ubestarfm, pch = 17, col = product_colour("ubestarfm"), cex = 0.8)
  abline(a = 0, b = 1)
  text(274, 327.5, paste0("(", letter, ") Sample number: ", nrow(rows)), adj = 0, cex = 1.7)
  legend(
    x      = 270,
    y      = 324,
    legend = product_lines(rows, "himawari", "Himawari-8"),
    pch    = c(17, NA, NA),
    col    = product_colour("himawari"),
    bg     = "white",
    cex    = 1.3
  )
  legend(
    "bottomright",
    legend = c(product_lines(rows, "estarfm", "ESTARFM"), product_lines(rows, "ubestarfm", "ubESTARFM")),
    pch    = c(19, NA, NA, 17, NA, NA),
    col    = rep(product_colour(c("estarfm", "ubestarfm")), each = 3),
    bg     = "white",
    cex    = 1.3
  )
}

map_file <- function(example, product) {
  suffix <- ifelse(product == "himawari", "", "_modis")
  paste0("fig12_", tolower(example$site), "_", product, suffix, "_", example$date, ".tif")
}

save_png("fig12_fusion_with_himawari.png", width = 1760, height = 2120, res = 144, pointsize = 9, draw = function() {
  layout(rbind(matrix(1:12, nrow = 4, byrow = TRUE), 13), heights = c(1.06, 1, 1, 1, 0.48))
  par(oma = c(0.5, 3.6, 0.5, 0.5), cex = 1)

  par(mar = c(2.4, 2.6, 0.4, 0.6))
  for (example_index in seq_len(nrow(EXAMPLES))) {
    draw_scatter(select_site_records(EXAMPLES$site[example_index]), letters[example_index])

    if (example_index == 1) {
      mtext(expression(paste("Fused vs ", italic("in-situ"), " LST (K)")), side = 2, line = 2.8, cex = 1.9)
    }
  }

  par(mar = c(0.5, 2.6, 0.5, 0.6))
  for (product_index in seq_along(PRODUCTS)) {
    for (example_index in seq_len(nrow(EXAMPLES))) {
      draw_lst_map(read_lst(map_file(EXAMPLES[example_index, ], PRODUCTS[product_index])), MAP_LIMITS)
      draw_panel_letter(letters[3 * product_index + example_index])

      if (example_index == 1) {
        mtext(ROW_TITLES[product_index], side = 2, line = 1.2, cex = 2.3)
      }

      if (product_index == length(PRODUCTS)) {
        mtext(EXAMPLES$name[example_index], side = 1, line = 1.8, cex = 2.1)
      }
    }
  }

  # Horizontal colour scale below the maps.
  par(mar = c(4, 2.6, 3.4, 1.4))
  steps <- seq(MAP_LIMITS[1], MAP_LIMITS[2], length.out = 65)
  plot.new()
  plot.window(xlim = MAP_LIMITS, ylim = c(0, 1), xaxs = "i", yaxs = "i")
  rect(steps[-65], 0, steps[-1], 1, col = temperature_ramp(64), border = NA)
  box()
  axis(1, at = seq(280, 320, 10), labels = seq(280, 320, 10), cex.axis = 1.7, padj = 0.3, gap.axis = -1)
  mtext("LST (K)", side = 1, line = 3, cex = 1.7)
})
