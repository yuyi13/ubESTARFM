#!/usr/bin/env Rscript
# Script: 04_fill_gaps.R
# Objective: Tutorial 4: fill a gap in the coarse time series, fuse, and mask the filled place again.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-27
# Last updated: 2026-12-27
# Inputs: The five example images of the package.
# Outputs: 04_filled_20160218.tif, 04_fused_20160218.tif and 04_fused_masked_20160218.tif.
# Usage: Rscript tutorials/04_fill_gaps.R [--output-dir DIR] [--workers N] [--quick]
# Dependencies: R packages terra and ubestarfm.

library(ubestarfm)

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE)
source(file.path(dirname(normalizePath(script_path)), "tutorial_arguments.R"))
args <- tutorial_arguments()
images <- ubestarfm_example_data()
lst_range <- c(250, 350)

# The example images are complete. To have a gap whose true values are known,
# an elliptical "cloud" is cut out of the coarse image of the target date.
complete <- terra::rast(images$coarse_target)
rows  <- terra::init(complete, "row")
cols  <- terra::init(complete, "col")
cloud <- ((rows - 211) / 70)^2 + ((cols - 241) / 100)^2 <= 1
gappy <- terra::mask(complete, cloud, maskvalues = TRUE)
in_cloud <- terra::values(cloud, mat = FALSE) == 1

# Step 1: fill the gap through time, pixel by pixel. The coarse images of
# 5 February and 8 March lie 13 and 19 days from the target date, so the limit
# is set to 30 days.
series <- list(terra::rast(images$coarse_1), gappy, terra::rast(images$coarse_2))
dates  <- c("2016-02-05", "2016-02-18", "2016-03-08")
filled <- ubestarfm_fill_gaps(
  series,
  dates = dates,
  method = "linear",
  limit = 30,
  workers = args$workers
)[[2L]]
terra::writeRaster(
  filled,
  file.path(args$output_dir, "04_filled_20160218.tif"),
  overwrite = TRUE
)
difference <- (terra::values(filled, mat = FALSE) - terra::values(complete, mat = FALSE))[in_cloud]
cat(sprintf("Pixels in the gap: %d of %d\n", sum(in_cloud), length(in_cloud)))
cat(sprintf(
  "Filled against removed values: bias %+.2f K, RMSD %.2f K\n",
  mean(difference),
  sqrt(mean(difference^2))
))

# The Savitzky-Golay filter takes the same series. Three dates leave it
# nothing to smooth, so it returns the linear values here; it is meant for a
# longer series, such as daily images:
#   ubestarfm_fill_gaps(daily_images, dates = daily_dates, method = "savgol",
#                       window_length = 7L, polyorder = 2L, limit = 8)

# Step 2: fuse with the filled image, and with the gap left open.
model <- ubestarfm_train(
  images$fine_1,
  images$fine_2,
  images$coarse_1,
  images$coarse_2,
  window_radius = if (args$quick) 3L else 25L,
  workers = args$workers
)
fused <- ubestarfm_predict(
  model,
  filled,
  value_range = lst_range,
  output_path = file.path(args$output_dir, "04_fused_20160218.tif"),
  overwrite = TRUE,
  workers = args$workers
)
open_gap <- ubestarfm_predict(model, gappy, value_range = lst_range, workers = args$workers)

# Step 3: where the fused image should hold observed values only, mask the
# filled place again.
masked <- terra::mask(fused, cloud, maskvalues = TRUE)
terra::writeRaster(
  masked,
  file.path(args$output_dir, "04_fused_masked_20160218.tif"),
  overwrite = TRUE
)
count_valid <- function(raster) sum(is.finite(terra::values(raster, mat = FALSE)))
cat(sprintf("Fused pixels with the gap left open: %d\n", count_valid(open_gap)))
cat(sprintf("Fused pixels with the gap filled:    %d\n", count_valid(fused)))
cat(sprintf("Fused pixels after masking:          %d\n", count_valid(masked)))
