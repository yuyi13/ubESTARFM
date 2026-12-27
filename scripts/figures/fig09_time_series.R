#!/usr/bin/env Rscript
# Script: fig09_time_series.R
# Objective: Draw Fig. 9, the time series of in-situ, MODIS, ESTARFM and ubESTARFM LST at the 12 sites from 2013 to 2021.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: source_data/fig05_fig09_validation_fused_modis.csv, source_data/training_dates.csv, source_data/study_sites.csv
# Outputs: outputs/fig09_time_series.png
# Usage: Rscript scripts/figures/fig09_time_series.R
# Dependencies: base R

source(file.path(dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)), "figure_utils.R"))
source(file.path(get_script_dir(), "time_series_utils.R"))

records <- read_series_records()
records <- records[complete.cases(records[, SERIES$column]), ]

save_png("fig09_time_series.png", width = 2600, height = 1350, res = 144, pointsize = 9, draw = function() {
  draw_time_series_page(records, read_sites())
})
