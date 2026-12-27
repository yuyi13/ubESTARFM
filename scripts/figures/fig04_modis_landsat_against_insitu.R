#!/usr/bin/env Rscript
# Script: fig04_modis_landsat_against_insitu.R
# Objective: Draw Fig. 4, MODIS and Landsat LST against in-situ LST at the 12 OzFlux sites.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: source_data/fig04_validation_modis_landsat.csv, source_data/study_sites.csv
# Outputs: outputs/fig04_modis_landsat_against_insitu.png
# Usage: Rscript scripts/figures/fig04_modis_landsat_against_insitu.R
# Dependencies: base R

source(file.path(dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)), "figure_utils.R"))
source(file.path(get_script_dir(), "scatter_utils.R"))

records <- read.csv(source_data_path("fig04_validation_modis_landsat.csv"))
sites   <- read_sites()

save_png("fig04_modis_landsat_against_insitu.png", width = 2400, height = 1650, res = 144, pointsize = 9, draw = function() {
  set_panel_layout(3, 4)

  for (site_index in seq_len(nrow(sites))) {
    site <- records[records$sitename == sites$sitename[site_index], ]
    draw_scatter_panel(
      reference     = site$in_situ,
      upper         = site$modis,
      lower         = site$landsat,
      upper_product = "modis",
      lower_product = "landsat",
      upper_name    = "MODIS",
      lower_name    = "Landsat",
      line_colours  = PRODUCT_COLOURS[c("modis", "landsat")],
      title         = paste0("(", letters[site_index], ") ", sites$sitename[site_index]),
      show_metrics  = TRUE,
      draw_first    = "upper"
    )
  }

  draw_shared_titles(expression(paste(italic("In-situ"), " LST (K)")), "Remotely sensed LST (K)")
})
