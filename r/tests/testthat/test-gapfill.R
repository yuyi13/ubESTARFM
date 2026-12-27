# Script: test-gapfill.R
# Objective: Check the linear and the Savitzky-Golay gap filling against base R.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-27
# Last updated: 2026-12-27
# Inputs: Synthetic series and the example images.
# Outputs: testthat assertions.
# Usage: Rscript -e 'testthat::test_file("r/tests/testthat/test-gapfill.R", package = "ubestarfm")'
# Dependencies: R packages testthat, terra and ubestarfm.

as_series <- function(values) {
  lapply(values, function(value) matrix(value, nrow = 1L, ncol = 1L))
}

from_series <- function(filled) {
  vapply(filled, function(values) values[1, 1], numeric(1))
}

test_that("linear filling matches approx() inside the series", {
  set.seed(1L)
  count <- 40L
  signal <- 300 + 8 * sin(seq_len(count) / 6) + stats::rnorm(count, sd = 0.5)
  observed <- signal
  observed[sample.int(count, 12L)] <- NA_real_
  filled <- from_series(
    ubestarfm:::ubestarfm_fill_gaps_arrays(as_series(observed), limit = NULL, extend = FALSE)
  )
  expected <- stats::approx(
    which(is.finite(observed)),
    observed[is.finite(observed)],
    xout = seq_len(count)
  )$y

  expect_equal(filled, expected, tolerance = 1e-12)
  expect_identical(filled[is.finite(observed)], observed[is.finite(observed)])
})

test_that("limit and extend follow the rule of imginterp", {
  observed <- c(NA, 10, NA, NA, NA, NA, 22, NA)
  fill <- function(...) {
    from_series(ubestarfm:::ubestarfm_fill_gaps_arrays(as_series(observed), dates = 0:7, ...))
  }

  expect_equal(fill(limit = NULL), c(10, 10, 12.4, 14.8, 17.2, 19.6, 22, 22))
  expect_equal(fill(limit = 2), c(10, 10, 10, 10, 22, 22, 22, 22))
  expect_equal(fill(limit = 2, extend = FALSE), c(NA, 10, NA, NA, NA, NA, 22, NA))
})

test_that("dates set the weights and may be calendar dates", {
  observed <- as_series(c(1, NA, 5))
  numbers <- ubestarfm:::ubestarfm_fill_gaps_arrays(observed, dates = c(0, 1, 4), limit = NULL)
  days <- ubestarfm:::ubestarfm_fill_gaps_arrays(
    observed,
    dates = c("2016-02-05", "2016-02-06", "2016-02-09"),
    limit = NULL
  )
  dated <- ubestarfm:::ubestarfm_fill_gaps_arrays(
    observed,
    dates = as.Date(c("2016-02-05", "2016-02-06", "2016-02-09")),
    limit = NULL
  )

  expect_equal(from_series(numbers), c(1, 2, 5))
  expect_equal(from_series(days), c(1, 2, 5))
  expect_equal(from_series(dated), c(1, 2, 5))
  expect_error(
    ubestarfm:::ubestarfm_fill_gaps_arrays(observed, dates = c(0, 3, 2)),
    "increasing"
  )
  filtered <- ubestarfm:::ubestarfm_fill_gaps_arrays(
    as_series(c(300, 0, 304)),
    valid_range = lst_range
  )
  expect_equal(from_series(filtered), c(300, 302, 304))
})

test_that("a value exactly at the limit is used on an hourly axis", {
  # 49 hourly images with a value every 6 hours and a limit of 5 hours: every
  # gap has a value within the limit on both sides. In days, the distances
  # carry rounding, which must not push a value beyond the limit.
  hours    <- as.POSIXct("2016-02-05", tz = "UTC") + 3600 * (0:48)
  observed <- ifelse((0:48) %% 6 == 0, (0:48) / 6, NA_real_)
  fill <- function(...) {
    from_series(
      ubestarfm:::ubestarfm_fill_gaps_arrays(as_series(observed), dates = hours, extend = FALSE, ...)
    )
  }

  expect_equal(fill(limit = 5 / 24), (0:48) / 6, tolerance = 1e-12)
  expect_true(all(is.finite(fill(method = "savgol", limit = 5 / 24, window_length = 5L))))
  # One hour less leaves the gaps that are 5 hours from one of their values.
  expect_equal(sum(is.na(fill(limit = 4 / 24))), 16L)
})

test_that("dates as text are read in two forms only", {
  observed <- as_series(c(300, NA, 332))
  fill <- function(dates) {
    from_series(ubestarfm:::ubestarfm_fill_gaps_arrays(observed, dates = dates, limit = NULL))[2L]
  }

  # 13 of the 32 days lie before the gap.
  expect_equal(fill(c("2016-02-05", "2016-02-18", "2016-03-08")), 313)
  expect_equal(fill(c("20160205", "20160218", "20160308")), 313)
  expect_equal(fill(c("2016-02-05T00:00:00", "2016-02-18 00:00", "2016-03-08")), 313)
  expect_equal(fill(as.Date(c("2016-02-05", "2016-02-18", "2016-03-08"))), 313)
  expect_equal(
    fill(as.POSIXct(c("2016-02-05", "2016-02-18", "2016-03-08"), tz = "UTC")),
    313
  )
  # A day first, a year alone or a day that does not exist would be read as
  # another date without notice.
  expect_error(fill(c("05-02-2016", "18-02-2016", "08-03-2016")), "not understood")
  expect_error(fill(c("2016", "2017", "2018")), "not understood")
  expect_error(fill(c("2016/02/05", "2016/02/18", "2016/03/08")), "not understood")
  expect_error(fill(c("2016-02-05", "2016-02-30", "2016-03-08")), "not a calendar date")
  expect_error(fill(c("2016-04-30", "2016-04-31", "2016-05-02")), "not a calendar date")
})

test_that("dates as numbers that look like calendar dates are refused", {
  observed <- as_series(c(300, NA, 332))
  # 20160308 - 20160218 is 90, which is not the number of days between them.
  expect_error(
    ubestarfm:::ubestarfm_fill_gaps_arrays(
      observed,
      dates = c(20160205, 20160218, 20160308),
      limit = NULL
    ),
    "written as numbers"
  )
  # Days of the year and other numbers are taken as they are.
  filled <- ubestarfm:::ubestarfm_fill_gaps_arrays(observed, dates = c(36, 49, 68), limit = NULL)
  expect_equal(from_series(filled)[2L], 313)
})

test_that("the filter refuses a grid of too many steps", {
  # Seconds with one odd spacing: the common step is 1 second over 3 years.
  expect_error(
    ubestarfm:::ubestarfm_fill_gaps_arrays(
      as_series(c(300, NA, 302, 303, 304)),
      dates = c(0, 86400, 172801, 259200, 94608000),
      method = "savgol",
      window_length = 3L,
      polyorder = 1L
    ),
    "more than 1,000,000 steps"
  )
})

test_that("the Savitzky-Golay filter matches its textbook weights", {
  set.seed(2L)
  signal <- 300 + cumsum(stats::rnorm(30L))
  smoothed <- from_series(
    ubestarfm:::ubestarfm_fill_gaps_arrays(
      as_series(signal),
      method = "savgol",
      window_length = 5L,
      polyorder = 2L,
      replace = "all"
    )
  )
  # Quadratic filter over five points (Savitzky and Golay, 1964).
  weights <- c(-3, 12, 17, 12, -3) / 35
  expected <- as.numeric(stats::filter(signal, weights))
  inner <- 3:28

  expect_equal(smoothed[inner], expected[inner], tolerance = 1e-10)
  # At the ends the parabola of the first and of the last window is used.
  first <- stats::lm(y ~ poly(x, 2, raw = TRUE), data.frame(x = 1:5, y = signal[1:5]))
  expect_equal(smoothed[1:2], unname(stats::fitted(first)[1:2]), tolerance = 1e-9)

  observed <- signal
  observed[c(7, 8, 19)] <- NA_real_
  filled <- from_series(
    ubestarfm:::ubestarfm_fill_gaps_arrays(
      as_series(observed),
      method = "savgol",
      window_length = 5L,
      polyorder = 2L,
      limit = NULL
    )
  )
  expect_identical(filled[is.finite(observed)], observed[is.finite(observed)])
  expect_true(all(is.finite(filled)))
  # Calendar dates that are 13 and 19 days apart lie on a daily grid. With
  # the middle image missing, the filter returns the straight line.
  sparse <- as_series(c(300, NA, 310))
  sparse_dates <- c("2016-02-05", "2016-02-18", "2016-03-08")
  by_filter <- ubestarfm:::ubestarfm_fill_gaps_arrays(
    sparse,
    dates = sparse_dates,
    method = "savgol",
    limit = NULL
  )
  by_line <- ubestarfm:::ubestarfm_fill_gaps_arrays(sparse, dates = sparse_dates, limit = NULL)
  expect_equal(from_series(by_filter), from_series(by_line), tolerance = 1e-10)
  expect_equal(from_series(by_line)[2L], 300 + 13 / 32 * 10, tolerance = 1e-10)

  expect_error(
    ubestarfm:::ubestarfm_fill_gaps_arrays(
      as_series(signal[1:6]),
      dates = c(0, 1, 2.3, 3, 4, 5),
      method = "savgol",
      window_length = 5L
    ),
    "regular grid"
  )
})

test_that("rasters are filled and written", {
  images <- ubestarfm_example_data()
  series <- lapply(images[c("coarse_1", "coarse_target", "coarse_2")], terra::rast)
  series[[2L]][100:150, 100:150] <- NA
  outputs <- vapply(1:3, function(index) tempfile(fileext = ".tif"), character(1))
  filled <- ubestarfm_fill_gaps(
    series,
    dates = c("2016-02-05", "2016-02-18", "2016-03-08"),
    limit = 30,
    output_paths = outputs
  )

  expect_length(filled, 3L)
  expect_false(anyNA(terra::values(filled[[2L]])))
  expect_true(terra::compareGeom(filled[[2L]], series[[2L]], stopOnError = FALSE))
  expect_true(all(file.exists(outputs)))
  # The gap lies 13 days after the first and 19 days before the last image.
  before <- terra::values(series[[1L]], mat = FALSE)
  after  <- terra::values(series[[3L]], mat = FALSE)
  middle <- terra::values(filled[[2L]], mat = FALSE)
  cell   <- terra::cellFromRowCol(series[[2L]], 120, 120)
  expect_equal(middle[cell], before[cell] + 13 / 32 * (after[cell] - before[cell]), tolerance = 1e-6)
})
