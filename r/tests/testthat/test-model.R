# Script: test-model.R
# Objective: Check that models are validated and survive saving and loading.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: Synthetic scenes and temporary model files.
# Outputs: testthat assertions.
# Usage: Rscript -e 'testthat::test_file("r/tests/testthat/test-model.R", package = "ubestarfm")'
# Dependencies: R packages testthat and ubestarfm.

test_that("model validation rejects malformed models", {
  expect_error(
    ubestarfm_validate_model(list(schema_version = 2L)),
    "ubestarfm_model"
  )
  model <- train_scene(make_scene(), window_radius = 2L)
  broken <- model
  broken$candidate_masks <- broken$candidate_masks[-1L]
  expect_error(ubestarfm_validate_model(broken), "candidate_masks")
  broken <- model
  broken$method <- "zero_bias"
  expect_error(ubestarfm_validate_model(broken), "unsupported method")
})

test_that("models survive compressed and uncompressed round trips", {
  scene <- make_scene()
  for (method in c("ubestarfm", "estarfm", "starfm")) {
    model <- train_scene(scene, window_radius = 3L, method = method, n_classes = 3)
    for (compress in c(TRUE, FALSE)) {
      path <- tempfile(fileext = ".rds")
      ubestarfm_save_model(model, path, compress = compress)
      loaded <- ubestarfm_load_model(path)
      expect_identical(loaded$candidate_masks, model$candidate_masks)
      expect_identical(loaded$options, model$options)
      expect_identical(
        ubestarfm:::ubestarfm_predict_arrays(loaded, list(scene$target), lst_range),
        ubestarfm:::ubestarfm_predict_arrays(model, list(scene$target), lst_range)
      )
    }
  }
})

test_that("models of another version are rejected on load", {
  model <- train_scene(make_scene(), window_radius = 2L)
  model$schema_version <- 1L
  path <- tempfile(fileext = ".rds")
  saveRDS(model, path)

  expect_error(ubestarfm_load_model(path), "train the model again")
})
