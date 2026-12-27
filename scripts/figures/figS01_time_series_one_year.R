#!/usr/bin/env Rscript
# Script: figS01_time_series_one_year.R
# Objective: Draw Fig. S1, the time series of Fig. 9 shortened to one year.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: source_data/fig05_fig09_validation_fused_modis.csv, source_data/training_dates.csv, source_data/study_sites.csv
# Outputs: outputs/figS01_time_series_one_year.png
# Usage: Rscript scripts/figures/figS01_time_series_one_year.R
# Dependencies: base R

source(file.path(dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)), "figure_utils.R"))
source(file.path(get_script_dir(), "time_series_utils.R"))

sites <- read_sites()

# The year is 2018, or 2017 at Samford, which has no tower data for 2018.
year_of_site <- ifelse(sites$sitename == "Samford", 2017, 2018)

save_png("figS01_time_series_one_year.png", width = 2600, height = 1350, res = 144, pointsize = 9, draw = function() {
  draw_time_series_page(read_series_records(), sites, year_of_site = year_of_site, connect = TRUE, point_size = 0.7)
})
