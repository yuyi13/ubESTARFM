# Script: test-candidate-masks.R
# Objective: Check the similar pixels and the thresholds that training stores.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: Small fixtures, a synthetic scene and the example images.
# Outputs: testthat assertions.
# Usage: Rscript -e 'testthat::test_file("r/tests/testthat/test-candidate-masks.R", package = "ubestarfm")'
# Dependencies: R packages testthat and ubestarfm.

test_that("candidate bits use column-major local-window order", {
  fixture <- small_reference_fixture()
  model <- do.call(
    ubestarfm:::ubestarfm_train_arrays,
    c(fixture, list(window_radius = 1L, patch_size = 5L))
  )
  centre <- ubestarfm:::ubestarfm_unpack_candidates(model, row = 3L, col = 3L)

  expect_equal(centre$row, c(3L, 4L, 2L, 3L, 4L, 2L, 3L, 4L))
  expect_equal(centre$col, c(2L, 2L, 3L, 3L, 3L, 4L, 4L, 4L))
})

test_that("similar pixels need valid training images and a strict threshold", {
  fine_1   <- matrix(c(0, 1, 2, 3), nrow = 2L, byrow = TRUE)
  fine_2   <- fine_1
  coarse_1 <- fine_1 + 10
  coarse_2 <- fine_1 + 20
  coarse_1[1, 2] <- NA_real_
  model <- ubestarfm:::ubestarfm_train_arrays(
    fine_1, fine_2, coarse_1, coarse_2,
    window_radius = 1L,
    patch_size = 2L
  )
  candidates <- ubestarfm:::ubestarfm_unpack_candidates(model, row = 1L, col = 1L)

  expect_false(any(candidates$row == 1L & candidates$col == 2L))
  expect_true(all(candidates$row >= 1L & candidates$col >= 1L))
  expect_false(model$reference_valid[1, 2])
})

test_that("thresholds are the sample standard deviation of every patch", {
  scene <- make_scene()
  model <- train_scene(scene, window_radius = 2L, patch_size = 13L)

  expect_equal(dim(model$patch_thresholds), c(6L, 2L))
  expect_equal(
    model$patch_thresholds[[1, "fine_1"]],
    stats::sd(scene$fine_1[1:13, 1:13], na.rm = TRUE),
    tolerance = 1e-12
  )
  expect_equal(
    model$patch_thresholds[[6, "fine_2"]],
    stats::sd(scene$fine_2[14:26, 27:30], na.rm = TRUE),
    tolerance = 1e-12
  )
  # Four classes halve the threshold of two classes.
  narrow <- train_scene(scene, window_radius = 2L, patch_size = 13L, method = "estarfm")
  expect_equal(narrow$patch_thresholds * 2, model$patch_thresholds)
})

test_that("training does not depend on the number of threads", {
  scene <- make_scene()
  sequential <- train_scene(scene, window_radius = 3L, patch_size = 7L, workers = 1L)
  parallel   <- train_scene(scene, window_radius = 3L, patch_size = 7L, workers = 2L)

  expect_identical(sequential$candidate_masks, parallel$candidate_masks)
  expect_identical(sequential$patch_thresholds, parallel$patch_thresholds)
})

test_that("the model of the example stays below 80 MiB", {
  model <- train_example_model()

  expect_lt(as.numeric(object.size(model)), 80 * 1024^2)
  expect_type(model$candidate_masks, "raw")
  expect_equal(length(model$candidate_masks), 400L * 400L * 326L)
  expect_output(print(model), "ubestarfm, 2 pairs")
})
