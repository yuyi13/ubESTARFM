# Script: test-predict-api.R
# Objective: Check the public functions on the example images: methods, options, files.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The example images of the package and temporary output paths.
# Outputs: testthat assertions.
# Usage: Rscript -e 'testthat::test_file("r/tests/testthat/test-predict-api.R", package = "ubestarfm")'
# Dependencies: R packages testthat, terra and ubestarfm.

test_that("single and batch predictions keep the grid of the training images", {
  images <- ubestarfm_example_data()
  model <- train_example_model(window_radius = 2L, patch_size = 100L)
  output_path <- tempfile(fileext = ".tif")

  single <- ubestarfm_predict(
    model,
    images$coarse_target,
    value_range = lst_range,
    output_path = output_path
  )
  batch <- ubestarfm_predict_batch(
    model,
    list(images$coarse_target, images$coarse_target),
    value_range = lst_range
  )

  expect_s4_class(single, "SpatRaster")
  expect_true(file.exists(output_path))
  expect_true(terra::compareGeom(single, batch[[1L]], stopOnError = FALSE))
  expect_equal(terra::values(batch[[1L]]), terra::values(batch[[2L]]))
  expect_equal(
    terra::values(terra::rast(output_path)),
    terra::values(single),
    tolerance = 1e-6
  )
})

test_that("prediction needs a value range and refuses to overwrite", {
  images <- ubestarfm_example_data()
  model <- train_example_model(window_radius = 1L, patch_size = 100L)
  output_path <- tempfile(fileext = ".tif")
  file.create(output_path)

  expect_error(ubestarfm_predict(model, images$coarse_target), "value_range")
  expect_error(
    ubestarfm_predict(model, images$coarse_target, value_range = c(350, 250)),
    "increasing"
  )
  expect_error(
    ubestarfm_predict(
      model,
      images$coarse_target,
      value_range = lst_range,
      output_path = output_path
    ),
    "already exists"
  )
})

test_that("every method predicts the example", {
  images <- ubestarfm_example_data()
  patch_sizes <- c(ubestarfm = 200L, estarfm = 500L, starfm = 400L)
  for (method in names(patch_sizes)) {
    model <- train_example_model(method = method, window_radius = 3L)
    prediction <- ubestarfm_predict(
      model,
      images$coarse_target,
      value_range = lst_range,
      workers = 2L
    )
    values <- terra::values(prediction, mat = FALSE)

    expect_identical(model$method, method)
    expect_equal(model$parameters$patch_size, patch_sizes[[method]])
    expect_equal(sum(is.finite(values)), 159999L)
    expect_gt(mean(values, na.rm = TRUE), 280)
    expect_lt(mean(values, na.rm = TRUE), 340)
  }
})

test_that("options are checked", {
  expect_error(train_example_model(method = "fsdaf"), "method must be one of")
  expect_error(
    train_example_model(conversion = "none"),
    "Unknown option for ubestarfm: conversion"
  )
  expect_error(
    train_example_model(method = "estarfm", conversion = "fixed"),
    "conversion must be"
  )
  expect_error(train_example_model(n_classes = 0), "n_classes")
  expect_named(ubestarfm_options("estarfm"), c("n_classes", "conversion", "min_change"))

  images <- ubestarfm_example_data()
  model <- train_example_model(method = "starfm", window_radius = 2L, strict = TRUE, n_classes = 20)
  expect_true(model$options$strict)
  expect_equal(model$options$n_classes, 20)
  expect_error(
    ubestarfm_predict(model, images$coarse_target, value_range = c(-Inf, Inf)),
    "finite value_range"
  )
})

test_that("train once and predict a batch writes every target", {
  images <- ubestarfm_example_data()
  outputs <- c(tempfile(fileext = ".tif"), tempfile(fileext = ".tif"))
  predictions <- ubestarfm_fit_predict_batch(
    images$fine_1,
    images$fine_2,
    images$coarse_1,
    images$coarse_2,
    list(images$coarse_target, images$coarse_target),
    value_range = lst_range,
    output_paths = outputs,
    window_radius = 2L,
    patch_size = 100L
  )

  expect_length(predictions, 2L)
  expect_true(all(file.exists(outputs)))
})
