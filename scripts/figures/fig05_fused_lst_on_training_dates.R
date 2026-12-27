#!/usr/bin/env Rscript
# Script: fig05_fused_lst_on_training_dates.R
# Objective: Draw Fig. 5, ESTARFM and ubESTARFM LST against MODIS LST at the 12 sites on the training dates.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: source_data/fig05_fig09_validation_fused_modis.csv, source_data/training_dates.csv, source_data/study_sites.csv
# Outputs: outputs/fig05_fused_lst_on_training_dates.png
# Usage: Rscript scripts/figures/fig05_fused_lst_on_training_dates.R
# Dependencies: base R

source(file.path(dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)), "figure_utils.R"))
source(file.path(get_script_dir(), "scatter_utils.R"))

records <- read_fused_validation()
records <- records[records$training, ]
records <- records[complete.cases(records[, c("modis", "estarfm", "ubestarfm")]), ]
sites   <- read_sites()

save_png("fig05_fused_lst_on_training_dates.png", width = 2400, height = 1650, res = 144, pointsize = 9, draw = function() {
  set_panel_layout(3, 4)

  for (site_index in seq_len(nrow(sites))) {
    site <- records[records$sitename == sites$sitename[site_index], ]
    draw_scatter_panel(
      reference     = site$modis,
      upper         = site$ubestarfm,
      lower         = site$estarfm,
      upper_product = "ubestarfm",
      lower_product = "estarfm",
      upper_name    = "ubESTARFM",
      lower_name    = "ESTARFM",
      line_colours  = c("black", "red"),
      title         = paste0("(", letters[site_index], ") ", sites$sitename[site_index]),
      show_metrics  = TRUE,
      draw_first    = "upper"
    )
  }

  draw_shared_titles("MODIS LST (K)", "Fused LST (K)")
})
