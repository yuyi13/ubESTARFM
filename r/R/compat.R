# Script: compat.R
# Objective: Keep the function of the 2023 release, ubESTARFM(), working on the new kernel.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-28
# Inputs: The arguments of the 2023 function and five rasters.
# Outputs: A fine-resolution SpatRaster and a GeoTIFF.
# Usage: Internal package module; loaded through the ubestarfm namespace.
# Dependencies: R package ubestarfm.

#' The function of the 2023 release
#'
#' Keeps scripts written for ubESTARFM v2 working. New code should call
#' [ubestarfm_train()] once and [ubestarfm_predict()] for every target date.
#'
#' @param w Radius of the moving window in pixels.
#' @param DN_min Lower plausible value of the variable.
#' @param DN_max Upper plausible value of the variable.
#' @param patch_long Side of the patches in pixels.
#' @param tmp_path Accepted for compatibility and not used.
#' @param out_path Output GeoTIFF path.
#' @param method `"zero bias"` (ubESTARFM) or `"baseline"` (ubESTARFM without
#'   its bias correction, the ESTARFM baseline of Yu et al., 2023).
#' @param rst_fine1 Fine raster of the first training date.
#' @param rst_fine2 Fine raster of the second training date.
#' @param rst_coarse1 Coarse raster of the first training date.
#' @param rst_coarse2 Coarse raster of the second training date.
#' @param rst_coarse0 Coarse raster of the target date.
#'
#' @return A predicted `terra::SpatRaster`.
#' @examples
#' images <- ubestarfm_example_data()
#' out_path <- tempfile(fileext = ".tif")
#'
#' # A small window keeps the example fast; the default is 25.
#' lst <- ubESTARFM(
#'   w           = 3,
#'   DN_min      = 250,
#'   DN_max      = 350,
#'   out_path    = out_path,
#'   rst_fine1   = terra::rast(images$fine_1),
#'   rst_fine2   = terra::rast(images$fine_2),
#'   rst_coarse1 = terra::rast(images$coarse_1),
#'   rst_coarse2 = terra::rast(images$coarse_2),
#'   rst_coarse0 = terra::rast(images$coarse_target)
#' )
#' lst
#' unlink(out_path)
#' @export
ubESTARFM <- function(
  w = 25,
  DN_min,
  DN_max,
  patch_long = 200,
  tmp_path = tempdir(),
  out_path,
  method = "zero bias",
  rst_fine1,
  rst_fine2,
  rst_coarse1,
  rst_coarse2,
  rst_coarse0
) {
  bias_correction <- switch(
    method,
    "zero bias" = TRUE,
    "baseline"  = FALSE,
    stop("method must be 'zero bias' or 'baseline'.", call. = FALSE)
  )
  invisible(tmp_path)

  model <- ubestarfm_train(
    fine_1          = rst_fine1,
    fine_2          = rst_fine2,
    coarse_1        = rst_coarse1,
    coarse_2        = rst_coarse2,
    method          = "ubestarfm",
    window_radius   = as.integer(w),
    patch_size      = as.integer(patch_long),
    bias_correction = bias_correction
  )
  ubestarfm_predict(
    model,
    coarse_target = rst_coarse0,
    value_range   = c(DN_min, DN_max),
    output_path   = out_path,
    overwrite     = TRUE
  )
}
