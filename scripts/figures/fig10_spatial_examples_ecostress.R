#!/usr/bin/env Rscript
# Script: fig10_spatial_examples_ecostress.R
# Objective: Draw Fig. 10, MODIS, ECOSTRESS, ESTARFM and ubESTARFM LST at Great Western Woodlands and Tumbarumba on clear-sky days.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: source_data/fig10_<site>_<product>_<date>.tif
# Outputs: outputs/fig10_spatial_examples_ecostress.png
# Usage: Rscript scripts/figures/fig10_spatial_examples_ecostress.R
# Dependencies: terra

source(file.path(dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)), "figure_utils.R"))
source(file.path(get_script_dir(), "map_utils.R"))

PRODUCTS <- c("modis", "ecostress", "estarfm", "ubestarfm")

regions <- list(
  list(
    files  = paste0("fig10_greatwesternwoodlands_", PRODUCTS, "_20190711.tif"),
    window = c(120.6, 120.7, -30.25, -30.15)
  ),
  list(
    files  = paste0("fig10_tumbarumba_", PRODUCTS, "_20200910.tif"),
    window = c(148.1, 148.2, -35.7, -35.6)
  )
)

save_png("fig10_spatial_examples_ecostress.png", width = 1950, height = 1820, res = 144, pointsize = 9, draw = function() {
  draw_region_page(
    regions       = regions,
    product_names = c("MODIS", "ECOSTRESS", "ESTARFM", "ubESTARFM"),
    limits        = c(270, 305),
    ticks         = seq(270, 305, 5)
  )
})
