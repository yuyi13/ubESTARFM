#!/usr/bin/env Rscript
# Script: 01_fuse_one_date.R
# Objective: Tutorial 1: train ubESTARFM on two dates and predict the fine image of one target date.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The five example images of the package.
# Outputs: 01_fused_20160218.tif in the output folder.
# Usage: Rscript tutorials/01_fuse_one_date.R [--output-dir DIR] [--workers N] [--quick]
# Dependencies: R packages terra and ubestarfm.

library(ubestarfm)

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE)
source(file.path(dirname(normalizePath(script_path)), "tutorial_arguments.R"))
args <- tutorial_arguments()

# Landsat (fine) and MODIS (coarse) land surface temperature on 5 February
# and 8 March 2016, and MODIS on the target date, 18 February 2016.
images <- ubestarfm_example_data()

# Step 1: train on the two dates that have a fine and a coarse image.
model <- ubestarfm_train(
  images$fine_1,
  images$fine_2,
  images$coarse_1,
  images$coarse_2,
  window_radius = if (args$quick) 3L else 25L,
  workers = args$workers
)

# Step 2: predict the fine image of the target date. value_range is the
# plausible range of the variable, here kelvin.
fused <- ubestarfm_predict(
  model,
  images$coarse_target,
  value_range = c(250, 350),
  output_path = file.path(args$output_dir, "01_fused_20160218.tif"),
  overwrite = TRUE,
  workers = args$workers
)

coarse_values <- terra::values(terra::rast(images$coarse_target), mat = FALSE)
fused_values  <- terra::values(fused, mat = FALSE)
cat(sprintf("Fused image: %d x %d pixels\n", terra::nrow(fused), terra::ncol(fused)))
cat(sprintf("Mean of the coarse image: %.2f K\n", mean(coarse_values, na.rm = TRUE)))
cat(sprintf("Mean of the fused image:  %.2f K\n", mean(fused_values, na.rm = TRUE)))
