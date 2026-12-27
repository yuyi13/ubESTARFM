# Script: test-predict.R
# Objective: Check the predictions of the three methods on small scenes.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-27
# Last updated: 2026-12-28
# Inputs: Small fixtures and synthetic scenes.
# Outputs: testthat assertions.
# Usage: Rscript -e 'testthat::test_file("r/tests/testthat/test-predict.R", package = "ubestarfm")'
# Dependencies: R packages testthat and ubestarfm.

predict_scene <- function(model, scene, value_range = lst_range, workers = 1L) {
  ubestarfm:::ubestarfm_predict_arrays(model, list(scene$target), value_range, workers)[[1L]]
}

test_that("ubESTARFM matches the published equations at every pixel", {
  scene <- make_scene(2L)
  for (correct in c(TRUE, FALSE)) {
    model <- train_scene(scene, window_radius = 4L, patch_size = 13L, bias_correction = correct)
    actual <- predict_scene(model, scene, workers = 2L)
    expected <- actual
    for (row in seq_len(nrow(actual))) {
      for (col in seq_len(ncol(actual))) {
        if (!is.na(actual[row, col])) {
          expected[row, col] <- reference_predict_pixel(model, scene$target, row, col, lst_range)
        }
      }
    }
    expect_equal(actual, expected, tolerance = 1e-12)
    expect_gt(sum(is.finite(actual)), 500L)
  }
})

test_that("a pixel is predicted where all five images are valid", {
  scene <- make_scene(3L)
  valid <- Reduce(`&`, lapply(scene, is.finite))
  for (method in c("ubestarfm", "estarfm", "starfm")) {
    model <- train_scene(scene, window_radius = 3L, method = method)
    expect_identical(is.finite(predict_scene(model, scene)), valid, info = method)
  }
})

test_that("too few similar pixels and an implausible value take their fallbacks", {
  fixture <- small_reference_fixture()
  model <- do.call(
    ubestarfm:::ubestarfm_train_arrays,
    c(fixture, list(window_radius = 1L, patch_size = 5L))
  )
  target <- fixture$coarse_1 + 0.5
  target[2:4, 2:4] <- NA_real_
  target[3, 3] <- fixture$coarse_1[3, 3] + 0.5
  actual <- ubestarfm:::ubestarfm_predict_arrays(model, list(target), c(-Inf, Inf))[[1L]]
  expect_equal(
    actual[3, 3],
    reference_predict_pixel(model, target, 3L, 3L, c(-Inf, Inf)),
    tolerance = 1e-10
  )

  target <- fixture$coarse_1 + 1000
  actual <- ubestarfm:::ubestarfm_predict_arrays(model, list(target), c(0, 1))[[1L]]
  expect_equal(
    actual[3, 3],
    reference_predict_pixel(model, target, 3L, 3L, c(0, 1)),
    tolerance = 1e-10
  )
})

test_that("a target equal to a training date returns its fine image", {
  scene <- make_scene(5L, gaps = FALSE)
  scene$coarse_1 <- scene$fine_1
  scene$coarse_2 <- scene$fine_2
  scene$target   <- scene$coarse_1
  for (method in c("ubestarfm", "estarfm")) {
    model <- train_scene(scene, window_radius = 4L, patch_size = 13L, method = method)
    expect_lt(max(abs(predict_scene(model, scene) - scene$fine_1)), 1e-6)
  }
})

test_that("ESTARFM without its regression equals ubESTARFM without its correction", {
  scene <- make_scene(6L)
  estarfm <- train_scene(
    scene,
    window_radius = 4L, patch_size = 13L,
    method = "estarfm", n_classes = 2, conversion = "none"
  )
  baseline <- train_scene(scene, window_radius = 4L, patch_size = 13L, bias_correction = FALSE)

  expect_identical(estarfm$candidate_masks, baseline$candidate_masks)
  expect_equal(predict_scene(estarfm, scene), predict_scene(baseline, scene), tolerance = 1e-12)
  # The regression changes the result where the coarse images changed enough.
  regression <- train_scene(
    scene,
    window_radius = 4L, patch_size = 13L,
    method = "estarfm", n_classes = 2, min_change = 4
  )
  expect_gt(max(abs(predict_scene(regression, scene) - predict_scene(estarfm, scene)), na.rm = TRUE), 0.01)
})

test_that("STARFM works with one pair and does not depend on the unit", {
  scene <- make_scene(7L, gaps = FALSE)
  one <- ubestarfm:::ubestarfm_train_arrays(
    scene$fine_1,
    coarse_1 = scene$coarse_1,
    method = "starfm",
    window_radius = 4L
  )
  expect_length(one$candidate_masks, 0L)
  expect_equal(dim(one$patch_thresholds), c(1L, 1L))
  # The threshold divides the standard deviation by n, as the reference does.
  n <- length(scene$fine_1)
  expect_equal(
    one$patch_thresholds[[1, 1]],
    stats::sd(scene$fine_1) * sqrt((n - 1) / n) * 2 / 40,
    tolerance = 1e-12
  )
  kelvin <- predict_scene(one, scene)
  expect_true(all(is.finite(kelvin)))

  scaled <- lapply(scene, function(values) values * 100)
  model <- ubestarfm:::ubestarfm_train_arrays(
    scaled$fine_1,
    coarse_1 = scaled$coarse_1,
    method = "starfm",
    window_radius = 4L
  )
  centikelvin <- predict_scene(model, scaled, value_range = lst_range * 100)
  expect_equal(centikelvin / 100, kelvin, tolerance = 1e-10)

  expect_error(
    ubestarfm:::ubestarfm_train_arrays(scene$fine_1, coarse_1 = scene$coarse_1, method = "estarfm"),
    "two pairs"
  )
})

test_that("single, batch and threaded predictions are identical", {
  scene <- make_scene(8L)
  for (method in c("ubestarfm", "estarfm", "starfm")) {
    model <- train_scene(scene, window_radius = 3L, method = method)
    batch <- ubestarfm:::ubestarfm_predict_arrays(
      model,
      list(scene$target, scene$target + 1),
      lst_range,
      workers = 2L
    )
    single <- ubestarfm:::ubestarfm_predict_arrays(model, list(scene$target + 1), lst_range)
    expect_identical(batch[[2L]], single[[1L]], info = method)
  }
})
