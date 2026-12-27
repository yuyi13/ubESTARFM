#!/usr/bin/env Rscript
# Script: fig06_spatial_examples_training_dates.R
# Objective: Draw Fig. 6, MODIS, Landsat, ESTARFM and ubESTARFM LST at Calperum and Samford on training dates.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: source_data/fig06_<site>_<product>_<date>.tif
# Outputs: outputs/fig06_spatial_examples_training_dates.png
# Usage: Rscript scripts/figures/fig06_spatial_examples_training_dates.R
# Dependencies: terra

source(file.path(dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)), "figure_utils.R"))
source(file.path(get_script_dir(), "map_utils.R"))

PRODUCTS <- c("modis", "landsat", "estarfm", "ubestarfm")

regions <- list(
  list(
    files  = paste0("fig06_calperum_", PRODUCTS, "_20141110.tif"),
    window = c(140.5, 140.6, -34.05, -33.95)
  ),
  list(
    files  = paste0("fig06_samford_", PRODUCTS, "_20161129.tif"),
    window = c(152.8, 152.9, -27.4, -27.3)
  )
)

save_png("fig06_spatial_examples_training_dates.png", width = 1950, height = 1820, res = 144, pointsize = 9, draw = function() {
  draw_region_page(
    regions       = regions,
    product_names = c("MODIS", "Landsat", "ESTARFM", "ubESTARFM"),
    limits        = c(290, 325),
    ticks         = seq(290, 325, 5)
  )
})
