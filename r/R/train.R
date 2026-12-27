# Script: train.R
# Objective: Train a fusion model of ubESTARFM, ESTARFM or STARFM on one or two dates.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-28
# Inputs: A fine and a coarse raster or matrix of one or two training dates.
# Outputs: Objects of class ubestarfm_model.
# Usage: Internal package module; loaded through the ubestarfm namespace.
# Dependencies: R packages terra and Rcpp, and the compiled kernel.

# The methods of the package, from the newest to the oldest.
ubestarfm_methods <- c("ubestarfm", "estarfm", "starfm")

#' Options of a method
#'
#' Lists the options that [ubestarfm_train()] accepts for a method, with their
#' defaults.
#'
#' @param method One of `"ubestarfm"`, `"estarfm"` and `"starfm"`.
#'
#' @details
#' All methods take `n_classes`: the threshold of similarity is twice the
#' standard deviation of the fine image divided by it.
#'
#' * `"ubestarfm"` (Yu et al., 2023): `bias_correction`, `TRUE` by default.
#'   Without it the method is the ESTARFM baseline of that article.
#' * `"estarfm"` (Zhu et al., 2010): `conversion`, `"regression"` (the
#'   conversion coefficient is estimated) or `"none"` (it is 1), and
#'   `min_change`, the smallest change of the coarse values between the
#'   training dates that allows the regression (2% of the upper bound of
#'   `value_range` when `NULL`).
#' * `"starfm"` (Gao et al., 2006): `fine_uncertainty` and
#'   `coarse_uncertainty` (0.5% of the width of `value_range` when `NULL`),
#'   `strict` (a candidate needs a smaller spectral and a smaller temporal
#'   difference than the central pixel) and `temporal_weight` (whether the
#'   temporal difference enters the weight; with two pairs when `NULL`).
#'
#' @return A named list.
#' @examples
#' ubestarfm_options("estarfm")
#' @export
ubestarfm_options <- function(method = "ubestarfm") {
  method <- match.arg(method, ubestarfm_methods)
  switch(
    method,
    ubestarfm = list(n_classes = 2, bias_correction = TRUE),
    estarfm   = list(n_classes = 4, conversion = "regression", min_change = NULL),
    starfm    = list(
      n_classes          = 40,
      fine_uncertainty   = NULL,
      coarse_uncertainty = NULL,
      strict             = FALSE,
      temporal_weight    = NULL
    )
  )
}

# Patch side within which the threshold of similarity is calculated, as in the
# source of each method. NULL takes the whole image as one patch.
ubestarfm_default_patch_size <- function(method) {
  switch(method, ubestarfm = 200L, estarfm = 500L, starfm = NULL)
}

ubestarfm_resolve_options <- function(method, options) {
  resolved <- ubestarfm_options(method)
  if (length(options) > 0L && (is.null(names(options)) || any(names(options) == ""))) {
    stop("The options of a method must be named.", call. = FALSE)
  }
  unknown <- setdiff(names(options), names(resolved))
  if (length(unknown) > 0L) {
    stop(
      "Unknown option for ", method, ": ", paste(unknown, collapse = ", "),
      ". It takes ", paste(names(resolved), collapse = ", "), ".",
      call. = FALSE
    )
  }
  # A NULL option stays in the list; modifyList() would drop it.
  for (name in names(options)) {
    resolved[name] <- list(options[[name]])
  }

  n_classes <- as.numeric(resolved$n_classes)
  if (length(n_classes) != 1L || !is.finite(n_classes) || n_classes <= 0) {
    stop("n_classes must be a positive number.", call. = FALSE)
  }
  resolved$n_classes <- n_classes
  if (method == "ubestarfm") {
    resolved$bias_correction <- isTRUE(as.logical(resolved$bias_correction))
  }
  if (method == "estarfm") {
    if (!resolved$conversion %in% c("regression", "none")) {
      stop("conversion must be \"regression\" or \"none\".", call. = FALSE)
    }
  }
  if (method == "starfm") {
    for (name in c("fine_uncertainty", "coarse_uncertainty")) {
      value <- resolved[[name]]
      if (!is.null(value) && !(is.numeric(value) && length(value) == 1L && value >= 0)) {
        stop(name, " must not be negative.", call. = FALSE)
      }
    }
    resolved$strict <- isTRUE(as.logical(resolved$strict))
  }
  resolved
}

ubestarfm_positive_integer <- function(value, name) {
  value <- suppressWarnings(as.integer(value))
  if (length(value) != 1L || is.na(value) || value < 1L) {
    stop(name, " must be a positive integer.", call. = FALSE)
  }
  value
}

# Images in the order of the kernel: every image row by row, one after another.
ubestarfm_row_major <- function(matrices) {
  unlist(lapply(matrices, function(values) as.vector(t(values))), use.names = FALSE)
}

ubestarfm_train_arrays <- function(
  fine_1,
  fine_2 = NULL,
  coarse_1 = NULL,
  coarse_2 = NULL,
  method = "ubestarfm",
  window_radius = 25L,
  patch_size = NULL,
  workers = 1L,
  metadata = NULL,
  options = list()
) {
  if (!is.character(method) || length(method) != 1L || !method %in% ubestarfm_methods) {
    stop(
      "method must be one of ", paste(ubestarfm_methods, collapse = ", "), ".",
      call. = FALSE
    )
  }
  options       <- ubestarfm_resolve_options(method, options)
  window_radius <- ubestarfm_positive_integer(window_radius, "window_radius")
  workers       <- ubestarfm_positive_integer(workers, "workers")

  if (is.null(coarse_1)) {
    stop("coarse_1 is required.", call. = FALSE)
  }
  if (is.null(fine_2) != is.null(coarse_2)) {
    stop("fine_2 and coarse_2 must be given together.", call. = FALSE)
  }
  if (is.null(fine_2)) {
    if (method != "starfm") {
      stop(
        method, " needs two pairs of images; only starfm takes one pair.",
        call. = FALSE
      )
    }
    references <- list(fine_1 = fine_1, coarse_1 = coarse_1)
  } else {
    references <- list(
      fine_1   = fine_1,
      fine_2   = fine_2,
      coarse_1 = coarse_1,
      coarse_2 = coarse_2
    )
  }
  if (!all(vapply(references, is.matrix, logical(1)))) {
    stop("All training inputs must be matrices.", call. = FALSE)
  }
  dimensions <- lapply(references, dim)
  if (!all(vapply(dimensions, identical, logical(1), dimensions[[1L]]))) {
    stop("All training matrices must have identical dimensions.", call. = FALSE)
  }
  references <- lapply(references, function(values) {
    storage.mode(values) <- "double"
    values[!is.finite(values)] <- NA_real_
    values
  })
  nrow <- nrow(references$fine_1)
  ncol <- ncol(references$fine_1)
  if (!any(Reduce(`&`, lapply(references, is.finite)))) {
    stop("The training images share no valid pixel.", call. = FALSE)
  }

  if (is.null(patch_size)) {
    patch_size <- ubestarfm_default_patch_size(method)
  }
  # One patch for the whole image.
  patch_size <- if (is.null(patch_size)) {
    max(nrow, ncol)
  } else {
    ubestarfm_positive_integer(patch_size, "patch_size")
  }

  # ESTARFM and ubESTARFM store the similar pixels and divide the standard
  # deviation by n - 1 (IDL, R); STARFM searches while it predicts and
  # divides by n.
  with_masks <- method != "starfm"
  trained <- ubestarfm_train_cpp(
    ubestarfm_row_major(references),
    length(references),
    nrow,
    ncol,
    window_radius,
    patch_size,
    options$n_classes,
    with_masks,
    with_masks,
    workers
  )
  thresholds <- trained$thresholds
  colnames(thresholds) <- names(references)[seq_len(length(references) %/% 2L)]

  if (is.null(metadata)) {
    metadata <- list()
  }
  metadata$nrow <- nrow
  metadata$ncol <- ncol
  model <- new_ubestarfm_model(
    method           = method,
    options          = options,
    reference_values = references,
    reference_valid  = matrix(trained$valid, nrow = nrow, ncol = ncol, byrow = TRUE),
    candidate_masks  = trained$masks,
    mask_bytes       = trained$mask_bytes,
    patch_thresholds = thresholds,
    metadata         = metadata,
    parameters       = list(
      window_radius = window_radius,
      patch_size    = patch_size,
      mask_side     = 2L * window_radius + 1L,
      mask_bytes    = trained$mask_bytes
    )
  )
  ubestarfm_validate_model(model)
  model
}

#' Train a fusion model
#'
#' Trains on one or two dates that have both a fine and a coarse image. The
#' model then predicts the fine image of any date with a coarse image, see
#' [ubestarfm_predict()].
#'
#' @param fine_1,coarse_1 Fine and coarse image of the first training date: a
#'   file path or a single-layer `terra::SpatRaster`, on the same grid.
#' @param fine_2,coarse_2 Images of the second training date. `"ubestarfm"`
#'   and `"estarfm"` need them; `"starfm"` also works with one date.
#' @param method `"ubestarfm"` (Yu et al., 2023) corrects the bias locally;
#'   `"estarfm"` (Zhu et al., 2010) and `"starfm"` (Gao et al., 2006) are the
#'   earlier methods of the family.
#' @param window_radius Radius of the moving window in pixels; 25 gives 51 by
#'   51 pixels.
#' @param patch_size Side of the patches within which the threshold of
#'   similarity is calculated. Defaults: 200 (`"ubestarfm"`), 500
#'   (`"estarfm"`), the whole image (`"starfm"`), as in the sources of the
#'   methods.
#' @param workers Number of threads.
#' @param ... Options of the method, see [ubestarfm_options()].
#'
#' @details
#' The `"estarfm"` option reproduces the behaviour of the program that
#' Xiaolin Zhu released (IDL, 27 July 2018,
#' <https://xiaolinzhu.weebly.com/open-source-code.html>). The package holds
#' no code of that program.
#'
#' @return An object of class `ubestarfm_model`.
#' @references
#' Gao, F., Masek, J., Schwaller, M. and Hall, F., 2006. On the blending of
#' the Landsat and MODIS surface reflectance: predicting daily Landsat surface
#' reflectance. IEEE Transactions on Geoscience and Remote Sensing, 44(8),
#' 2207-2218.
#'
#' Zhu, X., Chen, J., Gao, F., Chen, X. and Masek, J. G., 2010. An enhanced
#' spatial and temporal adaptive reflectance fusion model for complex
#' heterogeneous regions. Remote Sensing of Environment, 114(11), 2610-2623.
#'
#' Yu, Y., Renzullo, L. J., McVicar, T. R., Malone, B. P. and Tian, S., 2023.
#' Generating daily 100 m resolution land surface temperature estimates
#' continentally using an unbiased spatiotemporal fusion approach. Remote
#' Sensing of Environment, 297, 113784.
#' @examples
#' images <- ubestarfm_example_data()
#' model <- ubestarfm_train(
#'   images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
#'   window_radius = 3L
#' )
#' model
#' @export
ubestarfm_train <- function(
  fine_1,
  fine_2 = NULL,
  coarse_1 = NULL,
  coarse_2 = NULL,
  method = "ubestarfm",
  window_radius = 25L,
  patch_size = NULL,
  workers = 1L,
  ...
) {
  if (is.null(coarse_1) || is.null(fine_2) != is.null(coarse_2)) {
    stop(
      "Give fine_1 and coarse_1, and fine_2 and coarse_2 together.",
      call. = FALSE
    )
  }
  sources <- if (is.null(fine_2)) {
    list(fine_1 = fine_1, coarse_1 = coarse_1)
  } else {
    list(fine_1 = fine_1, fine_2 = fine_2, coarse_1 = coarse_1, coarse_2 = coarse_2)
  }
  inputs <- Map(ubestarfm_read_raster, sources, names(sources))
  ubestarfm_validate_geometry(lapply(inputs, `[[`, "raster"))

  template <- inputs$fine_1$raster
  metadata <- list(
    nrow       = terra::nrow(template),
    ncol       = terra::ncol(template),
    extent     = unname(as.vector(terra::ext(template))),
    resolution = unname(terra::res(template)),
    crs        = terra::crs(template, proj = TRUE),
    nodata     = terra::NAflag(template)
  )
  arguments <- c(
    lapply(inputs, `[[`, "values"),
    list(
      method        = method,
      window_radius = window_radius,
      patch_size    = patch_size,
      workers       = workers,
      metadata      = metadata,
      options       = list(...)
    )
  )
  do.call(ubestarfm_train_arrays, arguments)
}

# Rows and columns (from 1) of the similar pixels of one pixel.
ubestarfm_unpack_candidates <- function(model, row, col) {
  ubestarfm_validate_model(model)
  if (model$method == "starfm") {
    stop("A starfm model stores no similar pixels.", call. = FALSE)
  }
  row    <- as.integer(row)
  col    <- as.integer(col)
  radius <- model$parameters$window_radius
  side   <- model$parameters$mask_side
  nrow   <- model$metadata$nrow
  ncol   <- model$metadata$ncol
  if (row < 1L || row > nrow || col < 1L || col > ncol) {
    stop("row and col must identify a pixel of the model.", call. = FALSE)
  }

  cell  <- (row - 1) * ncol + (col - 1)
  bytes <- model$candidate_masks[cell * model$mask_bytes + seq_len(model$mask_bytes)]
  bits  <- which(as.logical(rawToBits(bytes))[seq_len(side^2)]) - 1L
  data.frame(
    row = row + bits %% side - radius,
    col = col + bits %/% side - radius
  )
}
