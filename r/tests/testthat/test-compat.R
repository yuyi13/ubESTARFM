# Script: test-compat.R
# Objective: Check that the function of the 2023 release gives the results of the new functions.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The example images of the package and temporary output paths.
# Outputs: testthat assertions.
# Usage: Rscript -e 'testthat::test_file("r/tests/testthat/test-compat.R", package = "ubestarfm")'
# Dependencies: R packages testthat, terra and ubestarfm.

call_published <- function(method, out_path, tmp_path = tempdir()) {
  images <- ubestarfm_example_data()
  ubESTARFM(
    w = 2L,
    DN_min = 250,
    DN_max = 350,
    patch_long = 100L,
    tmp_path = tmp_path,
    out_path = out_path,
    method = method,
    rst_fine1 = images$fine_1,
    rst_fine2 = images$fine_2,
    rst_coarse1 = images$coarse_1,
    rst_coarse2 = images$coarse_2,
    rst_coarse0 = images$coarse_target
  )
}

test_that("the published function matches explicit train and predict", {
  images <- ubestarfm_example_data()
  temporary_directory <- tempfile()
  dir.create(temporary_directory)
  unrelated <- file.path(temporary_directory, "unrelated.tif")
  terra::writeRaster(terra::rast(nrows = 1, ncols = 1, vals = 1), unrelated)
  output_path <- file.path(temporary_directory, "compatibility.tif")

  wrapped <- call_published("zero bias", output_path, temporary_directory)
  model <- train_example_model(window_radius = 2L, patch_size = 100L)
  explicit <- ubestarfm_predict(model, images$coarse_target, value_range = lst_range)

  expect_s4_class(wrapped, "SpatRaster")
  expect_true(file.exists(output_path))
  # The 2023 function averaged every GeoTIFF of tmp_path; this one leaves it.
  expect_true(file.exists(unrelated))
  expect_equal(terra::values(wrapped), terra::values(explicit))
})

test_that("the baseline of the published function is ubESTARFM without its correction", {
  images <- ubestarfm_example_data()
  wrapped <- call_published("baseline", tempfile(fileext = ".tif"))
  model <- train_example_model(window_radius = 2L, patch_size = 100L, bias_correction = FALSE)
  explicit <- ubestarfm_predict(model, images$coarse_target, value_range = lst_range)

  expect_equal(terra::values(wrapped), terra::values(explicit))
})

test_that("the published function checks the method name", {
  expect_error(
    call_published("unknown", tempfile(fileext = ".tif")),
    "zero bias.*baseline"
  )
})
