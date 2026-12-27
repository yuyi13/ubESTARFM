#!/usr/bin/env Rscript
# Script: 02_fuse_many_dates.R
# Objective: Tutorial 2: train once, predict several target dates, and reuse a saved model.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The five example images of the package.
# Outputs: Three fused GeoTIFFs and 02_model.rds in the output folder.
# Usage: Rscript tutorials/02_fuse_many_dates.R [--output-dir DIR] [--workers N] [--quick]
# Dependencies: R packages terra and ubestarfm.

library(ubestarfm)

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE)
source(file.path(dirname(normalizePath(script_path)), "tutorial_arguments.R"))
args <- tutorial_arguments()
images <- ubestarfm_example_data()

# Step 1: train once. The search for similar pixels depends only on the
# training dates, so one model serves every target date between them.
model <- ubestarfm_train(
  images$fine_1,
  images$fine_2,
  images$coarse_1,
  images$coarse_2,
  window_radius = if (args$quick) 3L else 25L,
  workers = args$workers
)
print(model)

# Step 2: predict a batch of dates. The example holds three coarse images:
# the two training dates and the date between them.
dates <- c("20160205" = "coarse_1", "20160218" = "coarse_target", "20160308" = "coarse_2")
fused <- ubestarfm_predict_batch(
  model,
  images[dates],
  value_range = c(250, 350),
  output_paths = file.path(args$output_dir, paste0("02_fused_", names(dates), ".tif")),
  overwrite = TRUE,
  workers = args$workers
)

# On a training date the fused image is the fine image of that date after
# the local bias correction: the detail of the fine image at the level of
# the coarse image.
for (index in seq_along(dates)) {
  coarse <- terra::rast(images[[dates[[index]]]])
  cat(sprintf(
    "%s: fused mean %.2f K, coarse mean %.2f K\n",
    names(dates)[index],
    mean(terra::values(fused[[index]], mat = FALSE), na.rm = TRUE),
    mean(terra::values(coarse, mat = FALSE), na.rm = TRUE)
  ))
}

# Step 3: save the model and predict in a later session.
model_path <- file.path(args$output_dir, "02_model.rds")
ubestarfm_save_model(model, model_path)
reloaded <- ubestarfm_load_model(model_path)
again <- ubestarfm_predict(
  reloaded,
  images$coarse_target,
  value_range = c(250, 350),
  workers = args$workers
)
same <- identical(terra::values(again), terra::values(fused[[2L]]))
cat(sprintf(
  "Saved model: %.0f MB; same prediction after loading: %s\n",
  file.size(model_path) / 1e6,
  same
))
