#!/usr/bin/env Rscript
# Script: 03_compare_methods.R
# Objective: Tutorial 3: run STARFM, ESTARFM and ubESTARFM on the same images and compare them.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-27
# Last updated: 2026-12-27
# Inputs: The five example images of the package.
# Outputs: One fused GeoTIFF per method and 03_summary.csv in the output folder.
# Usage: Rscript tutorials/03_compare_methods.R [--output-dir DIR] [--workers N] [--quick]
# Dependencies: R packages terra and ubestarfm.

library(ubestarfm)

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE)
source(file.path(dirname(normalizePath(script_path)), "tutorial_arguments.R"))
args <- tutorial_arguments()
images <- ubestarfm_example_data()
coarse <- terra::values(terra::rast(images$coarse_target), mat = FALSE)

# The three methods take the same images and the same value range. Each one
# keeps the defaults of its source; ubestarfm_options() lists them.
methods <- c(starfm = "STARFM", estarfm = "ESTARFM", ubestarfm = "ubESTARFM")
summary_table <- data.frame(
  method                = names(methods),
  mean_K                = NA_real_,
  mean_minus_coarse_K   = NA_real_,
  standard_deviation_K  = NA_real_
)
for (index in seq_along(methods)) {
  method <- names(methods)[index]
  model <- ubestarfm_train(
    images$fine_1,
    images$fine_2,
    images$coarse_1,
    images$coarse_2,
    method = method,
    window_radius = if (args$quick) 3L else 25L,
    workers = args$workers
  )
  fused <- ubestarfm_predict(
    model,
    images$coarse_target,
    value_range = c(250, 350),
    output_path = file.path(args$output_dir, paste0("03_", method, "_20160218.tif")),
    overwrite = TRUE,
    workers = args$workers
  )
  values <- terra::values(fused, mat = FALSE)
  summary_table$mean_K[index]               <- mean(values, na.rm = TRUE)
  summary_table$mean_minus_coarse_K[index]  <- mean(values - coarse, na.rm = TRUE)
  # Standard deviation over all pixels (divided by n), as in the Python twin.
  finite <- values[is.finite(values)]
  summary_table$standard_deviation_K[index] <- sqrt(mean((finite - mean(finite))^2))
}

# The example has no independent observation of the target date, so the table
# describes how the methods differ; it does not rank them.
print(format(summary_table, digits = 5), row.names = FALSE)
utils::write.csv(
  summary_table,
  file.path(args$output_dir, "03_summary.csv"),
  row.names = FALSE
)
