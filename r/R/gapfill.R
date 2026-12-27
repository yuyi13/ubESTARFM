# Script: gapfill.R
# Objective: Fill the gaps of an image time series before or after a fusion.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-27
# Last updated: 2026-12-27
# Inputs: A time series of aligned rasters or matrices, with their dates.
# Outputs: The series with its gaps filled, as matrices, SpatRaster objects or GeoTIFFs.
# Usage: Internal package module; loaded through the ubestarfm namespace.
# Dependencies: R package terra and the compiled kernel.

# Largest number of steps of the regular grid that the filter works on.
ubestarfm_max_grid_steps <- 1e6

# Seconds since 1970 of dates given as text. A date has to be written as
# 2016-02-18 or 20160218, with a time as 2016-02-18T10:30:00.
ubestarfm_parse_dates <- function(dates) {
  text    <- trimws(dates)
  compact <- grepl("^[0-9]{8}$", text)
  text[compact] <- paste(
    substr(text[compact], 1L, 4L),
    substr(text[compact], 5L, 6L),
    substr(text[compact], 7L, 8L),
    sep = "-"
  )
  pattern <- "^[0-9]{4}-[0-9]{2}-[0-9]{2}([T ][0-9]{2}:[0-9]{2}(:[0-9]{2}([.][0-9]+)?)?)?$"
  unknown <- !grepl(pattern, text)
  if (any(unknown)) {
    stop(
      "The date \"", dates[which(unknown)[1L]], "\" is not understood. Write a date as ",
      "2016-02-18 or 20160218, with a time as 2016-02-18T10:30:00, or give Date or ",
      "POSIXct values.",
      call. = FALSE
    )
  }
  # Every entry gets a time of day, with seconds.
  text <- sub("T", " ", text, fixed = TRUE)
  text[nchar(text) == 10L] <- paste(text[nchar(text) == 10L], "00:00:00")
  text[nchar(text) == 16L] <- paste0(text[nchar(text) == 16L], ":00")
  stamps <- as.POSIXct(text, tz = "UTC", format = "%Y-%m-%d %H:%M:%OS")
  # as.POSIXct() turns 30 February into NA; a day such as 31 April is caught
  # by writing the date again.
  written <- format(stamps, "%Y-%m-%d", tz = "UTC")
  invalid <- is.na(stamps) | written != substr(text, 1L, 10L)
  if (any(invalid)) {
    stop(
      "The date \"", dates[which(invalid)[1L]], "\" is not a calendar date.",
      call. = FALSE
    )
  }
  floor(as.numeric(stamps))
}

# Whether every number reads as a calendar date written as YYYYMMDD.
ubestarfm_looks_like_compact_dates <- function(numbers) {
  if (any(!is.finite(numbers)) || any(numbers != round(numbers))) {
    return(FALSE)
  }
  if (any(numbers < 10000101) || any(numbers > 99991231)) {
    return(FALSE)
  }
  text <- sprintf("%08.0f", numbers)
  parsed <- tryCatch(ubestarfm_parse_dates(text), error = function(e) NULL)
  !is.null(parsed)
}

# Dates as increasing numbers, from 0 (days for calendar dates).
ubestarfm_time_axis <- function(dates, count) {
  if (is.null(dates)) {
    return(as.numeric(seq_len(count) - 1L))
  }
  if (length(dates) != count) {
    stop("dates must have one entry per image.", call. = FALSE)
  }
  seconds <- if (inherits(dates, "POSIXt")) {
    floor(as.numeric(as.POSIXct(dates)))
  } else if (inherits(dates, "Date")) {
    as.numeric(dates) * 86400
  } else if (is.character(dates)) {
    ubestarfm_parse_dates(dates)
  } else {
    NULL
  }
  times <- if (is.null(seconds)) {
    numbers <- as.numeric(dates)
    if (ubestarfm_looks_like_compact_dates(numbers)) {
      stop(
        "dates look like calendar dates written as numbers (YYYYMMDD), whose ",
        "differences are not days. Give them as text, such as \"20160218\", ",
        "or as Date values.",
        call. = FALSE
      )
    }
    numbers
  } else {
    (seconds - seconds[1L]) / 86400
  }
  if (anyNA(times) || any(!is.finite(times)) || any(diff(times) <= 0)) {
    stop("dates must be in increasing order, without repeats.", call. = FALSE)
  }
  times
}

# Step of the regular grid that holds every date. For spacings in whole
# numbers, such as days, this is their greatest common divisor: images on
# days 0, 13 and 32 lie on a daily grid. For other spacings it is the
# smallest one.
ubestarfm_grid_step <- function(times) {
  spacings <- diff(times)
  if (length(spacings) == 0L) {
    return(1)
  }
  if (all(abs(spacings - round(spacings)) < 1e-9)) {
    divisor <- function(a, b) {
      while (b != 0) {
        remainder <- a %% b
        a <- b
        b <- remainder
      }
      a
    }
    return(Reduce(divisor, round(spacings)))
  }
  min(spacings)
}

ubestarfm_fill_gaps_arrays <- function(
  values,
  dates = NULL,
  method = "linear",
  limit = 5,
  extend = TRUE,
  valid_range = NULL,
  window_length = 7L,
  polyorder = 2L,
  replace = "gaps",
  workers = 1L
) {
  method <- match.arg(method, c("linear", "savgol"))
  if (!is.list(values) || length(values) < 1L || !all(vapply(values, is.matrix, logical(1)))) {
    stop("values must be a non-empty list of matrices.", call. = FALSE)
  }
  dimensions <- dim(values[[1L]])
  if (!all(vapply(values, function(x) all(dim(x) == dimensions), logical(1)))) {
    stop("All matrices must have identical dimensions.", call. = FALSE)
  }
  count   <- length(values)
  times   <- ubestarfm_time_axis(dates, count)
  workers <- ubestarfm_positive_integer(workers, "workers")
  if (!is.null(valid_range)) {
    valid_range <- ubestarfm_validate_value_range(valid_range)
  }
  values <- lapply(values, function(x) {
    storage.mode(x) <- "double"
    if (!is.null(valid_range)) {
      x[!is.na(x) & (x < valid_range[1L] | x > valid_range[2L])] <- NA_real_
    }
    x[!is.finite(x)] <- NA_real_
    x
  })
  limit <- if (is.null(limit)) Inf else as.numeric(limit)
  if (length(limit) != 1L || is.na(limit) || limit < 0) {
    stop("limit must not be negative.", call. = FALSE)
  }
  series <- ubestarfm_row_major(values)

  if (method == "linear") {
    filled <- ubestarfm_fill_linear_cpp(series, times, limit, isTRUE(extend), workers)
  } else {
    replace       <- match.arg(replace, c("gaps", "all"))
    window_length <- as.integer(window_length)
    polyorder     <- as.integer(polyorder)
    if (is.na(window_length) || window_length < 3L || window_length %% 2L == 0L) {
      stop("window_length must be an odd number of at least 3.", call. = FALSE)
    }
    if (is.na(polyorder) || polyorder < 0L || polyorder >= window_length) {
      stop("polyorder must be smaller than window_length.", call. = FALSE)
    }
    # The filter works on a regular grid; a date without an image is an
    # empty step of that grid.
    step      <- ubestarfm_grid_step(times)
    positions <- (times - times[1L]) / step
    slots     <- round(positions)
    if (any(abs(positions - slots) > 1e-6)) {
      stop(
        "savgol needs dates on a regular grid, such as daily images with ",
        "missing days. Use method = \"linear\" for other dates.",
        call. = FALSE
      )
    }
    if (slots[count] + 1 > ubestarfm_max_grid_steps) {
      stop(
        "The dates span more than 1,000,000 steps of ", format(step), ", the regular ",
        "grid that holds them. Use method = \"linear\" for such dates.",
        call. = FALSE
      )
    }
    if (slots[count] + 1 < window_length) {
      stop("The series is shorter than window_length.", call. = FALSE)
    }
    filled <- ubestarfm_fill_savgol_cpp(
      series,
      as.integer(slots),
      window_length,
      polyorder,
      limit / step,
      isTRUE(extend),
      replace == "all",
      workers
    )
  }

  cells <- prod(dimensions)
  lapply(seq_len(count), function(index) {
    x <- filled[(index - 1) * cells + seq_len(cells)]
    x[!is.finite(x)] <- NA_real_
    matrix(x, nrow = dimensions[1L], ncol = dimensions[2L], byrow = TRUE)
  })
}

#' Fill the gaps of an image time series
#'
#' Fills missing values pixel by pixel through time. Clouds leave gaps in both
#' the coarse and the fine images, and a fusion predicts only where all of its
#' images are valid. Filling the gaps first makes the images more complete.
#' Mask the filled places in the fused image afterwards when they should stay
#' empty.
#'
#' @param rasters The images in the order of time, on one grid: a list of file
#'   paths or single-layer `terra::SpatRaster` objects.
#' @param dates Date of every image: `Date`, `POSIXct`, text written as
#'   `"2016-02-18"`, `"20160218"` or `"2016-02-18T10:30:00"`, or numbers on a
#'   time axis, such as the day of the year. Without dates the images count as
#'   equally spaced.
#' @param method `"linear"` interpolates between the nearest valid values
#'   before and after a gap, as `imginterp` of the ImageFusion library, which
#'   Yu et al. (2023) used. `"savgol"` fits a Savitzky-Golay filter to the
#'   linearly interpolated series.
#' @param limit Largest distance in time between a gap and a value that fills
#'   it, in days for calendar dates and in the unit of `dates` otherwise.
#'   `NULL` sets no limit.
#' @param extend Whether a gap with a valid value on one side only takes that
#'   value.
#' @param valid_range Optional range; values outside it count as gaps.
#' @param window_length,polyorder Window (an odd number of time steps) and
#'   polynomial order of the Savitzky-Golay filter.
#' @param replace `"gaps"` keeps the valid values and fills the gaps with the
#'   filtered values; `"all"` replaces every value by the filtered one.
#' @param output_paths Optional GeoTIFF paths, one per image.
#' @param overwrite Whether existing files may be replaced.
#' @param workers Number of threads.
#'
#' @return A list of `terra::SpatRaster` objects.
#' @examples
#' images <- ubestarfm_example_data()
#' series <- lapply(images[c("coarse_1", "coarse_target", "coarse_2")], terra::rast)
#' series[[2]][100:150, 100:150] <- NA
#' filled <- ubestarfm_fill_gaps(
#'   series,
#'   dates = c("2016-02-05", "2016-02-18", "2016-03-08"),
#'   limit = 30
#' )
#' @export
ubestarfm_fill_gaps <- function(
  rasters,
  dates = NULL,
  method = "linear",
  limit = 5,
  extend = TRUE,
  valid_range = NULL,
  window_length = 7L,
  polyorder = 2L,
  replace = "gaps",
  output_paths = NULL,
  overwrite = FALSE,
  workers = 1L
) {
  if (!is.list(rasters)) {
    rasters <- as.list(rasters)
  }
  if (length(rasters) < 1L) {
    stop("rasters must contain at least one image.", call. = FALSE)
  }
  inputs <- lapply(
    seq_along(rasters),
    function(index) {
      ubestarfm_read_raster(rasters[[index]], paste0("rasters[[", index, "]]"))
    }
  )
  ubestarfm_validate_geometry(lapply(inputs, `[[`, "raster"))
  if (!is.null(output_paths) && length(output_paths) != length(inputs)) {
    stop("output_paths must have one entry per image.", call. = FALSE)
  }

  filled <- ubestarfm_fill_gaps_arrays(
    lapply(inputs, `[[`, "values"),
    dates         = dates,
    method        = method,
    limit         = limit,
    extend        = extend,
    valid_range   = valid_range,
    window_length = window_length,
    polyorder     = polyorder,
    replace       = replace,
    workers       = workers
  )
  results <- Map(ubestarfm_matrix_to_raster, filled, lapply(inputs, `[[`, "raster"))
  if (!is.null(output_paths)) {
    for (index in seq_along(results)) {
      ubestarfm_write_raster(
        results[[index]],
        output_paths[[index]],
        overwrite,
        terra::NAflag(inputs[[index]]$raster)
      )
    }
  }
  results
}
