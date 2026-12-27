#!/usr/bin/env Rscript
# Script: run_r_fixture.R
# Objective: Run every method and both gap fillers in R on the example images, for comparison with Python.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The example images of the R package and one output folder as argument.
# Outputs: One GeoTIFF in double precision per result, a model file and the size of the model.
# Usage: Rscript tests/cross_language/run_r_fixture.R <output-folder>
# Dependencies: R packages terra and ubestarfm.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: run_r_fixture.R <output-folder>", call. = FALSE)
}
output_directory <- normalizePath(args[1L], mustWork = TRUE)

library(ubestarfm)

images      <- ubestarfm_example_data()
value_range <- c(250, 350)

# Double precision keeps every digit, so that both languages can be compared
# to the last bits.
write_double <- function(raster, name) {
  terra::writeRaster(
    raster,
    file.path(output_directory, name),
    datatype = "FLT8S",
    overwrite = TRUE
  )
}

# ubESTARFM with the 2023 settings, also after saving and loading the model.
model <- ubestarfm_train(
  images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
  workers = 4L
)
write_double(
  ubestarfm_predict(model, images$coarse_target, value_range = value_range, workers = 4L),
  "ubestarfm.tif"
)
model_path <- file.path(output_directory, "model.rds")
ubestarfm_save_model(model, model_path)
write_double(
  ubestarfm_predict(
    ubestarfm_load_model(model_path),
    images$coarse_target,
    value_range = value_range,
    workers = 4L
  ),
  "ubestarfm_reloaded.tif"
)
writeLines(
  as.character(as.numeric(object.size(model))),
  file.path(output_directory, "model_size_bytes.txt")
)

# The earlier methods of the family, with a smaller window to save time.
cases <- list(
  ubestarfm_uncorrected = list(method = "ubestarfm", bias_correction = FALSE),
  estarfm               = list(method = "estarfm"),
  estarfm_low_threshold = list(method = "estarfm", min_change = 1),
  starfm                = list(method = "starfm"),
  starfm_strict         = list(method = "starfm", strict = TRUE, n_classes = 10)
)
for (name in names(cases)) {
  model <- do.call(
    ubestarfm_train,
    c(
      list(images$fine_1, images$fine_2, images$coarse_1, images$coarse_2),
      cases[[name]],
      list(window_radius = 10L, workers = 4L)
    )
  )
  write_double(
    ubestarfm_predict(model, images$coarse_target, value_range = value_range, workers = 4L),
    paste0(name, ".tif")
  )
}
model <- ubestarfm_train(
  fine_1 = images$fine_1,
  coarse_1 = images$coarse_1,
  method = "starfm",
  window_radius = 10L,
  workers = 4L
)
write_double(
  ubestarfm_predict(model, images$coarse_target, value_range = value_range, workers = 4L),
  "starfm_one_pair.tif"
)

# Gap filling of the three coarse images, with a hole in the middle one.
series <- lapply(images[c("coarse_1", "coarse_target", "coarse_2")], terra::rast)
series[[2L]][100:150, 100:150] <- NA
# Python reads the same dates written as 2016-02-05, 2016-02-18 and 2016-03-08.
dates <- c("20160205", "20160218", "20160308")
linear <- ubestarfm_fill_gaps(series, dates = dates, limit = 30, workers = 2L)
write_double(linear[[2L]], "fill_linear.tif")
savgol <- ubestarfm_fill_gaps(
  series,
  method = "savgol",
  window_length = 3L,
  polyorder = 1L,
  limit = NULL,
  replace = "all",
  workers = 2L
)
write_double(savgol[[2L]], "fill_savgol.tif")

# Files that the Python test wrote into the output folder: whole numbers with
# a missing value, a scale and an offset, and one image per hour.
scaled <- ubestarfm_read_raster(file.path(output_directory, "scaled_int16.tif"))
write_double(
  terra::setValues(terra::rast(scaled$raster), as.vector(t(scaled$values))),
  "scaled_int16_read.tif"
)

# Gap filling on an hourly time axis with a limit of 5 hours, which is the
# distance of some gaps from one of their values. The dates are given as
# POSIXct for one method and as text for the other.
hours       <- 0:12
hourly      <- file.path(output_directory, sprintf("hourly_%02d.tif", hours))
hourly_time <- as.POSIXct("2016-02-05", tz = "UTC") + 3600 * hours
hourly_text <- format(hourly_time, "%Y-%m-%dT%H:%M:%S", tz = "UTC")
filled <- list(
  linear = ubestarfm_fill_gaps(hourly, dates = hourly_time, limit = 5 / 24, extend = FALSE),
  savgol = ubestarfm_fill_gaps(
    hourly,
    dates = hourly_text,
    method = "savgol",
    limit = 5 / 24,
    extend = FALSE,
    window_length = 5L,
    polyorder = 2L
  )
)
for (method in names(filled)) {
  for (hour in c(1L, 3L, 5L, 6L, 11L)) {
    write_double(filled[[method]][[hour + 1L]], sprintf("hourly_%s_%02d.tif", method, hour))
  }
}
