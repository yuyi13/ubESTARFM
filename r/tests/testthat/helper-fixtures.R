# Script: helper-fixtures.R
# Objective: Provide the example images, small scenes and a reference in R for the tests.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The example images of the installed package.
# Outputs: Helper functions and in-memory fixtures.
# Usage: Loaded automatically by testthat.
# Dependencies: R package ubestarfm.

lst_range <- c(250, 350)

small_reference_fixture <- function() {
  fine_1   <- matrix(seq_len(25), nrow = 5L, byrow = TRUE)
  fine_2   <- fine_1 + 100
  coarse_1 <- fine_1 + 200
  coarse_2 <- fine_1 + 300
  coarse_1[2, 2] <- NA_real_
  list(
    fine_1   = fine_1,
    fine_2   = fine_2,
    coarse_1 = coarse_1,
    coarse_2 = coarse_2
  )
}

# A synthetic scene: four land cover classes in blocks, coarse images that are
# block means with a bias, and a target between the two training dates.
make_scene <- function(seed = 1L, nrow = 26L, ncol = 30L, gaps = TRUE) {
  set.seed(seed)
  block   <- 4L
  classes <- matrix(
    sample.int(4L, (nrow %/% block + 1L) * (ncol %/% block + 1L), replace = TRUE),
    nrow = nrow %/% block + 1L
  )
  classes <- classes[rep(seq_len(nrow(classes)), each = block), rep(seq_len(ncol(classes)), each = block)]
  classes <- classes[seq_len(nrow), seq_len(ncol)]
  noise   <- function(sd) matrix(stats::rnorm(nrow * ncol, sd = sd), nrow = nrow)
  fine_1  <- matrix(c(290, 296, 303, 310)[classes], nrow = nrow) + noise(0.8)
  fine_2  <- matrix(c(293, 301, 305, 318)[classes], nrow = nrow) + noise(0.8)
  coarsen <- function(image) {
    out <- image
    for (row in seq(1L, nrow, by = block)) {
      for (col in seq(1L, ncol, by = block)) {
        rows <- row:min(nrow, row + block - 1L)
        cols <- col:min(ncol, col + block - 1L)
        out[rows, cols] <- mean(image[rows, cols])
      }
    }
    out
  }
  coarse_1 <- coarsen(fine_1) + 2.0 + noise(0.3)
  coarse_2 <- coarsen(fine_2) + 3.5 + noise(0.3)
  target   <- 0.4 * coarse_1 + 0.6 * coarse_2 + 1.0 + noise(0.3)
  scene <- list(
    fine_1   = fine_1,
    fine_2   = fine_2,
    coarse_1 = coarse_1,
    coarse_2 = coarse_2,
    target   = target
  )
  if (gaps) {
    counts <- c(fine_1 = 5L, fine_2 = 4L, coarse_1 = 6L, coarse_2 = 3L, target = 30L)
    for (name in names(counts)) {
      scene[[name]][sample.int(nrow * ncol, counts[[name]])] <- NA_real_
    }
  }
  scene
}

# Train on a scene; further arguments are the options of the method.
train_scene <- function(
  scene,
  method = "ubestarfm",
  window_radius = 25L,
  patch_size = NULL,
  workers = 1L,
  ...
) {
  ubestarfm:::ubestarfm_train_arrays(
    scene$fine_1,
    scene$fine_2,
    scene$coarse_1,
    scene$coarse_2,
    method        = method,
    window_radius = window_radius,
    patch_size    = patch_size,
    workers       = workers,
    options       = list(...)
  )
}

train_example_model <- function(...) {
  images <- ubestarfm_example_data()
  ubestarfm_train(
    fine_1   = images$fine_1,
    fine_2   = images$fine_2,
    coarse_1 = images$coarse_1,
    coarse_2 = images$coarse_2,
    ...
  )
}

# Prediction of one pixel by ubESTARFM, with or without the bias correction,
# written in R from the published equations. It takes the similar pixels from
# the model and shares no code with the kernel beyond them.
reference_predict_pixel <- function(model, coarse_target, row, col, value_range) {
  radius <- model$parameters$window_radius
  nrow   <- model$metadata$nrow
  ncol   <- model$metadata$ncol
  rows   <- max(1L, row - radius):min(nrow, row + radius)
  cols   <- max(1L, col - radius):min(ncol, col + radius)
  correct <- model$options$bias_correction

  fine_1   <- model$reference_values$fine_1
  fine_2   <- model$reference_values$fine_2
  coarse_1 <- model$reference_values$coarse_1
  coarse_2 <- model$reference_values$coarse_2
  target_valid <- model$reference_valid & is.finite(coarse_target)
  window_valid <- target_valid[rows, cols, drop = FALSE]

  candidates <- ubestarfm:::ubestarfm_unpack_candidates(model, row = row, col = col)
  keep <- is.finite(coarse_target[cbind(candidates$row, candidates$col)])
  candidates <- candidates[keep, , drop = FALSE]

  target_window   <- coarse_target[rows, cols, drop = FALSE][window_valid]
  coarse_1_window <- coarse_1[rows, cols, drop = FALSE][window_valid]
  coarse_2_window <- coarse_2[rows, cols, drop = FALSE][window_valid]

  if (nrow(candidates) > 5L) {
    index <- cbind(candidates$row, candidates$col)
    fine_candidates_1   <- fine_1[index]
    fine_candidates_2   <- fine_2[index]
    coarse_candidates_1 <- coarse_1[index]
    coarse_candidates_2 <- coarse_2[index]

    bias_1 <- if (correct) mean(coarse_candidates_1) - mean(fine_candidates_1) else 0
    bias_2 <- if (correct) mean(coarse_candidates_2) - mean(fine_candidates_2) else 0
    fine_candidates_1 <- fine_candidates_1 + bias_1
    fine_candidates_2 <- fine_candidates_2 + bias_2
    fine_pixel_1      <- fine_1[row, col] + bias_1
    fine_pixel_2      <- fine_2[row, col] + bias_2

    similarity <- 1 - 0.5 * (
      abs(
        (fine_candidates_1 - coarse_candidates_1) /
          (fine_candidates_1 + coarse_candidates_1)
      ) +
        abs(
          (fine_candidates_2 - coarse_candidates_2) /
            (fine_candidates_2 + coarse_candidates_2)
        )
    )
    similarity[!(similarity >= -1 & similarity <= 1)] <- 0.5
    distance <- 1 + sqrt(
      (col - candidates$col)^2 + (row - candidates$row)^2
    ) / radius
    combined <- (1 - similarity) * distance + 1e-7
    weight   <- (1 / combined) / sum(1 / combined)

    difference_1 <- abs(mean(target_window - coarse_1_window)) + 1e-10
    difference_2 <- abs(mean(target_window - coarse_2_window)) + 1e-10
    temporal_1   <- (1 / difference_1) / (1 / difference_1 + 1 / difference_2)
    temporal_2   <- 1 - temporal_1

    target_candidates <- coarse_target[index]
    prediction_1 <- fine_pixel_1 + sum(weight * (target_candidates - coarse_candidates_1))
    prediction_2 <- fine_pixel_2 + sum(weight * (target_candidates - coarse_candidates_2))
    prediction   <- temporal_1 * prediction_1 + temporal_2 * prediction_2
    if (prediction <= value_range[1] || prediction >= value_range[2]) {
      prediction <- temporal_1 * sum(weight * fine_candidates_1) +
        temporal_2 * sum(weight * fine_candidates_2)
    }
    return(prediction)
  }

  fine_pixel_1 <- fine_1[row, col]
  fine_pixel_2 <- fine_2[row, col]
  if (correct) {
    fine_pixel_1 <- fine_pixel_1 -
      mean(fine_1[rows, cols, drop = FALSE][window_valid]) +
      mean(coarse_1_window)
    fine_pixel_2 <- fine_pixel_2 -
      mean(fine_2[rows, cols, drop = FALSE][window_valid]) +
      mean(coarse_2_window)
  }
  difference_1 <- mean(target_window - coarse_1_window) + 1e-10
  difference_2 <- mean(target_window - coarse_2_window) + 1e-10
  temporal_1   <- (1 / abs(difference_1)) /
    (1 / abs(difference_1) + 1 / abs(difference_2))
  temporal_1 * (fine_pixel_1 + difference_1) +
    (1 - temporal_1) * (fine_pixel_2 + difference_2)
}
