# Script: predict.R
# Objective: Predict the fine image of one or more target dates with a fusion model.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-28
# Inputs: A fusion model, coarse target rasters, the value range and output paths.
# Outputs: Predicted matrices, SpatRaster objects and GeoTIFFs.
# Usage: Internal package module; loaded through the ubestarfm namespace.
# Dependencies: R package terra and the compiled kernel.

ubestarfm_validate_value_range <- function(value_range) {
  if (
    !is.numeric(value_range) ||
      length(value_range) != 2L ||
      anyNA(value_range) ||
      value_range[1L] >= value_range[2L]
  ) {
    stop(
      "value_range must contain an increasing lower and upper bound.",
      call. = FALSE
    )
  }
  as.numeric(value_range)
}

ubestarfm_predict_arrays <- function(
  model,
  coarse_targets,
  value_range,
  workers = 1L
) {
  ubestarfm_validate_model(model)
  value_range <- ubestarfm_validate_value_range(value_range)
  workers     <- ubestarfm_positive_integer(workers, "workers")
  if (!is.list(coarse_targets) || length(coarse_targets) < 1L) {
    stop("coarse_targets must be a non-empty list of matrices.", call. = FALSE)
  }
  nrow <- model$metadata$nrow
  ncol <- model$metadata$ncol
  fits <- vapply(
    coarse_targets,
    function(values) is.matrix(values) && all(dim(values) == c(nrow, ncol)),
    logical(1)
  )
  if (!all(fits)) {
    stop("All target matrices must match the images of the model.", call. = FALSE)
  }
  coarse_targets <- lapply(coarse_targets, function(values) {
    storage.mode(values) <- "double"
    values[!is.finite(values)] <- NA_real_
    values
  })
  references <- ubestarfm_row_major(model$reference_values)
  targets    <- ubestarfm_row_major(coarse_targets)
  options    <- model$options
  radius     <- model$parameters$window_radius

  if (model$method == "starfm") {
    span <- value_range[2L] - value_range[1L]
    if (!is.finite(span)) {
      stop("starfm needs a finite value_range.", call. = FALSE)
    }
    # 0.5% of the range: 50 for reflectance stored as 0-10000.
    default_uncertainty <- 0.005 * span
    pairs               <- length(model$reference_values) %/% 2L
    fine_uncertainty    <- options$fine_uncertainty
    coarse_uncertainty  <- options$coarse_uncertainty
    temporal_weight     <- options$temporal_weight
    predicted <- ubestarfm_predict_starfm_cpp(
      references,
      length(model$reference_values),
      model$patch_thresholds,
      model$parameters$patch_size,
      targets,
      nrow,
      ncol,
      length(coarse_targets),
      radius,
      options$strict,
      if (is.null(temporal_weight)) pairs == 2L else isTRUE(as.logical(temporal_weight)),
      if (is.null(fine_uncertainty)) default_uncertainty else fine_uncertainty,
      if (is.null(coarse_uncertainty)) default_uncertainty else coarse_uncertainty,
      10000 / span,
      workers
    )
  } else {
    regression <- model$method == "estarfm" && options$conversion == "regression"
    min_change <- 0
    if (regression) {
      min_change <- options$min_change
      if (is.null(min_change)) {
        # 2% of the upper bound, as in the code of Zhu.
        if (!is.finite(value_range[2L])) {
          stop(
            "estarfm needs a finite value_range or the option min_change.",
            call. = FALSE
          )
        }
        min_change <- 0.02 * value_range[2L]
      }
    }
    predicted <- ubestarfm_predict_estarfm_cpp(
      references,
      model$candidate_masks,
      targets,
      nrow,
      ncol,
      length(coarse_targets),
      radius,
      model$method == "ubestarfm" && options$bias_correction,
      regression,
      min_change,
      # Rule for an abnormal similarity: that of the 2023 release for
      # ubESTARFM, that of the code of 2018 for ESTARFM.
      if (model$method == "ubestarfm") 0L else 1L,
      value_range[1L],
      value_range[2L],
      workers
    )
  }

  # The kernel returns the images one after another, each row by row. The
  # positions are counted in doubles: whole numbers of R end at 2^31 - 1,
  # which a batch of large images exceeds.
  cells <- as.numeric(nrow) * ncol
  lapply(seq_along(coarse_targets), function(index) {
    values <- predicted[(index - 1) * cells + seq_len(cells)]
    values[!is.finite(values)] <- NA_real_
    matrix(values, nrow = nrow, ncol = ncol, byrow = TRUE)
  })
}

ubestarfm_template_from_model <- function(model) {
  extent <- model$metadata$extent
  terra::rast(
    nrows = model$metadata$nrow,
    ncols = model$metadata$ncol,
    xmin  = extent[1L],
    xmax  = extent[2L],
    ymin  = extent[3L],
    ymax  = extent[4L],
    crs   = model$metadata$crs
  )
}

#' Predict several target dates
#'
#' @param model A model from [ubestarfm_train()] or [ubestarfm_load_model()].
#' @param coarse_targets A list of coarse images of the target dates: file
#'   paths or single-layer `terra::SpatRaster` objects on the grid of the
#'   model.
#' @param value_range Plausible range of the variable, for example
#'   `c(250, 350)` for land surface temperature in kelvin, `c(-1, 1)` for a
#'   vegetation index or `c(0, 10000)` for scaled reflectance. `"ubestarfm"`
#'   and `"estarfm"` replace a prediction at or beyond these bounds by the
#'   weighted mean of the similar fine pixels; `"estarfm"` and `"starfm"` also
#'   scale their thresholds with it.
#' @param output_paths Optional GeoTIFF paths, one per target.
#' @param overwrite Whether existing files may be replaced.
#' @param workers Number of threads.
#'
#' @return A list of predicted `terra::SpatRaster` objects.
#' @examples
#' images <- ubestarfm_example_data()
#' model <- ubestarfm_train(
#'   images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
#'   window_radius = 3L
#' )
#'
#' # One model predicts every target date, here on two threads.
#' fused <- ubestarfm_predict_batch(
#'   model,
#'   list(images$coarse_target, images$coarse_2),
#'   value_range = c(250, 350),
#'   workers     = 2L
#' )
#' fused[[1]]
#' @export
ubestarfm_predict_batch <- function(
  model,
  coarse_targets,
  value_range,
  output_paths = NULL,
  overwrite = FALSE,
  workers = 1L
) {
  ubestarfm_validate_model(model)
  if (!is.list(coarse_targets)) {
    coarse_targets <- as.list(coarse_targets)
  }
  if (length(coarse_targets) < 1L) {
    stop("coarse_targets must contain at least one raster.", call. = FALSE)
  }
  inputs <- lapply(
    seq_along(coarse_targets),
    function(index) {
      ubestarfm_read_raster(
        coarse_targets[[index]],
        paste0("coarse_targets[[", index, "]]")
      )
    }
  )
  model_template <- ubestarfm_template_from_model(model)
  ubestarfm_validate_geometry(c(
    list(model_template),
    lapply(inputs, `[[`, "raster")
  ))
  if (!is.null(output_paths) && length(output_paths) != length(inputs)) {
    stop("output_paths must have one entry per target.", call. = FALSE)
  }

  matrices <- ubestarfm_predict_arrays(
    model,
    lapply(inputs, `[[`, "values"),
    value_range = value_range,
    workers = workers
  )
  predictions <- Map(
    ubestarfm_matrix_to_raster,
    matrices,
    lapply(inputs, `[[`, "raster")
  )
  if (!is.null(output_paths)) {
    for (index in seq_along(predictions)) {
      ubestarfm_write_raster(
        predictions[[index]],
        output_paths[[index]],
        overwrite,
        model$metadata$nodata
      )
    }
  }
  predictions
}

#' Predict one target date
#'
#' @inheritParams ubestarfm_predict_batch
#' @param coarse_target Coarse image of the target date: a file path or a
#'   single-layer `terra::SpatRaster` on the grid of the model.
#' @param output_path Optional GeoTIFF path.
#'
#' @return A predicted `terra::SpatRaster`.
#' @examples
#' images <- ubestarfm_example_data()
#' model <- ubestarfm_train(
#'   images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
#'   window_radius = 3L
#' )
#' lst <- ubestarfm_predict(model, images$coarse_target, value_range = c(250, 350))
#' lst
#' @export
ubestarfm_predict <- function(
  model,
  coarse_target,
  value_range,
  output_path = NULL,
  overwrite = FALSE,
  workers = 1L
) {
  output_paths <- if (is.null(output_path)) NULL else list(output_path)
  ubestarfm_predict_batch(
    model,
    list(coarse_target),
    value_range = value_range,
    output_paths = output_paths,
    overwrite = overwrite,
    workers = workers
  )[[1L]]
}

#' Train once and predict a batch of target dates
#'
#' @inheritParams ubestarfm_train
#' @inheritParams ubestarfm_predict_batch
#' @param ... Further arguments of [ubestarfm_train()]: `method`,
#'   `window_radius`, `patch_size` and the options of the method.
#'
#' @return A list of predicted `terra::SpatRaster` objects.
#' @examples
#' images <- ubestarfm_example_data()
#' fused <- ubestarfm_fit_predict_batch(
#'   images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
#'   coarse_targets = list(images$coarse_target, images$coarse_2),
#'   value_range    = c(250, 350),
#'   window_radius  = 3L
#' )
#' length(fused)
#' @export
ubestarfm_fit_predict_batch <- function(
  fine_1,
  fine_2,
  coarse_1,
  coarse_2,
  coarse_targets,
  value_range,
  output_paths = NULL,
  overwrite = FALSE,
  workers = 1L,
  ...
) {
  model <- ubestarfm_train(
    fine_1,
    fine_2,
    coarse_1,
    coarse_2,
    workers = workers,
    ...
  )
  ubestarfm_predict_batch(
    model,
    coarse_targets,
    value_range = value_range,
    output_paths = output_paths,
    overwrite = overwrite,
    workers = workers
  )
}
