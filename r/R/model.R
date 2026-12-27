# Script: model.R
# Objective: Define, check, print, save and load trained fusion models.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-28
# Inputs: Training images, similar pixels, thresholds, spatial metadata and options.
# Outputs: Validated objects of class ubestarfm_model, and RDS files.
# Usage: Internal package module; loaded through the ubestarfm namespace.
# Dependencies: Base R and utils.

ubestarfm_schema_version <- 2L

new_ubestarfm_model <- function(
  method,
  options,
  reference_values,
  reference_valid,
  candidate_masks,
  mask_bytes,
  patch_thresholds,
  metadata,
  parameters
) {
  structure(
    list(
      schema_version   = ubestarfm_schema_version,
      package_version  = as.character(utils::packageVersion("ubestarfm")),
      method           = method,
      options          = options,
      reference_values = reference_values,
      reference_valid  = reference_valid,
      candidate_masks  = candidate_masks,
      mask_bytes       = as.integer(mask_bytes),
      patch_thresholds = patch_thresholds,
      metadata         = metadata,
      parameters       = parameters
    ),
    class = "ubestarfm_model"
  )
}

#' Check a fusion model
#'
#' @param model An object expected to inherit from `ubestarfm_model`.
#'
#' @return The model, invisibly, when it is valid.
#' @examples
#' images <- ubestarfm_example_data()
#' model <- ubestarfm_train(
#'   images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
#'   window_radius = 3L
#' )
#' ubestarfm_validate_model(model)
#'
#' # An object of another class stops with an error.
#' try(ubestarfm_validate_model(list()))
#' @export
ubestarfm_validate_model <- function(model) {
  if (!inherits(model, "ubestarfm_model")) {
    stop("model must inherit from ubestarfm_model.", call. = FALSE)
  }
  if (!identical(model$schema_version, ubestarfm_schema_version)) {
    stop(
      "Unsupported model version ", format(model$schema_version),
      "; train the model again.",
      call. = FALSE
    )
  }
  if (!is.character(model$method) || !model$method %in% ubestarfm_methods) {
    stop("The model names an unsupported method.", call. = FALSE)
  }

  pairs <- length(model$reference_values) %/% 2L
  required <- if (pairs == 2L) {
    c("fine_1", "fine_2", "coarse_1", "coarse_2")
  } else {
    c("fine_1", "coarse_1")
  }
  if (!is.list(model$reference_values) || !identical(names(model$reference_values), required)) {
    stop("The model must hold the training images of one or two pairs.", call. = FALSE)
  }
  if (model$method != "starfm" && pairs != 2L) {
    stop(model$method, " needs two pairs of images.", call. = FALSE)
  }

  if (!is.list(model$metadata) || !all(c("nrow", "ncol") %in% names(model$metadata))) {
    stop("The metadata of the model must contain nrow and ncol.", call. = FALSE)
  }
  expected <- c(model$metadata$nrow, model$metadata$ncol)
  fits <- vapply(
    model$reference_values,
    function(values) is.matrix(values) && all(dim(values) == expected),
    logical(1)
  )
  if (!all(fits)) {
    stop("The training images do not match the dimensions of the model.", call. = FALSE)
  }
  if (!is.logical(model$reference_valid) || !all(dim(model$reference_valid) == expected)) {
    stop("reference_valid must match the training images.", call. = FALSE)
  }

  if (!is.raw(model$candidate_masks)) {
    stop("candidate_masks must be stored as a raw vector.", call. = FALSE)
  }
  mask_length <- if (model$method == "starfm") {
    0
  } else {
    prod(expected) * as.numeric(model$mask_bytes)
  }
  if (length(model$candidate_masks) != mask_length) {
    stop("candidate_masks do not match the images and the window.", call. = FALSE)
  }

  patch_size <- model$parameters$patch_size
  n_patches  <- ceiling(expected[1L] / patch_size) * ceiling(expected[2L] / patch_size)
  if (!is.matrix(model$patch_thresholds) || !all(dim(model$patch_thresholds) == c(n_patches, pairs))) {
    stop("patch_thresholds do not match the patches and the pairs.", call. = FALSE)
  }

  invisible(model)
}

#' @export
print.ubestarfm_model <- function(x, ...) {
  pairs <- length(x$reference_values) %/% 2L
  cat(
    "<ubestarfm_model> ", x$method, ", ", pairs, if (pairs == 1L) " pair" else " pairs", "\n",
    "  images: ", x$metadata$nrow, " x ", x$metadata$ncol, " pixels\n",
    "  window: ", x$parameters$mask_side, " x ", x$parameters$mask_side,
    " pixels; patches of ", x$parameters$patch_size, " pixels\n",
    "  size:   ", format(utils::object.size(x), units = "MB"), "\n",
    sep = ""
  )
  invisible(x)
}

#' Save a fusion model
#'
#' @param model A model from [ubestarfm_train()].
#' @param path Destination RDS path.
#' @param compress Compression passed to [saveRDS()].
#'
#' @return The normalised output path, invisibly.
#' @examples
#' images <- ubestarfm_example_data()
#' model <- ubestarfm_train(
#'   images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
#'   window_radius = 3L
#' )
#' path <- tempfile(fileext = ".rds")
#' ubestarfm_save_model(model, path)
#' file.exists(path)
#' unlink(path)
#' @export
ubestarfm_save_model <- function(model, path, compress = TRUE) {
  ubestarfm_validate_model(model)
  saveRDS(model, path, compress = compress)
  invisible(normalizePath(path, mustWork = TRUE))
}

#' Load a fusion model
#'
#' @param path Path of a model saved by [ubestarfm_save_model()].
#'
#' @return A checked `ubestarfm_model`.
#' @examples
#' images <- ubestarfm_example_data()
#' model <- ubestarfm_train(
#'   images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
#'   window_radius = 3L
#' )
#' path <- tempfile(fileext = ".rds")
#' ubestarfm_save_model(model, path)
#'
#' # The loaded model predicts as the trained one.
#' restored <- ubestarfm_load_model(path)
#' identical(restored, model)
#' unlink(path)
#' @export
ubestarfm_load_model <- function(path) {
  model <- readRDS(path)
  ubestarfm_validate_model(model)
  model
}
