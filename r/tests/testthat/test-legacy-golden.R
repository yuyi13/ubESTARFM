# Script: test-legacy-golden.R
# Objective: Check that ubESTARFM in R reproduces the fused image of the 2023 release.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The example images and tests/fixtures/legacy/fused_result.tif of the repository.
# Outputs: testthat assertions.
# Usage: Rscript -e 'testthat::test_file("r/tests/testthat/test-legacy-golden.R", package = "ubestarfm")'
# Dependencies: R packages testthat, terra and ubestarfm.

test_that("ubESTARFM matches the published fused image", {
  # The published image is kept once, with the tests of the repository. A
  # built package does not carry it, and the test is then skipped.
  legacy_path <- testthat::test_path(
    "..", "..", "..", "tests", "fixtures", "legacy", "fused_result.tif"
  )
  skip_if_not(file.exists(legacy_path), "The published image is in the repository only.")

  images <- ubestarfm_example_data()
  model <- train_example_model(workers = 4L)
  modern <- ubestarfm_predict(
    model,
    images$coarse_target,
    value_range = lst_range,
    workers = 4L
  )
  legacy <- terra::rast(legacy_path)

  # The 2023 defaults: window of 51 pixels, patches of 200 pixels.
  expect_equal(model$parameters$window_radius, 25L)
  expect_equal(model$parameters$patch_size, 200L)
  expect_true(terra::compareGeom(modern, legacy, stopOnError = FALSE))
  modern_values <- terra::values(modern, mat = FALSE)
  legacy_values <- terra::values(legacy, mat = FALSE)
  expect_identical(is.na(modern_values), is.na(legacy_values))
  finite <- is.finite(modern_values) & is.finite(legacy_values)
  # Half a step of the 32-bit values of the published file is 1.53e-5 K near 300 K.
  expect_lte(max(abs(modern_values[finite] - legacy_values[finite])), 2e-5)
})
