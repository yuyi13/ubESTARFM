# Script: package.R
# Objective: Describe the package and register its compiled code.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The compiled symbols of the kernel.
# Outputs: The registration of the package namespace.
# Usage: Internal package module; loaded through the ubestarfm namespace.
# Dependencies: R package Rcpp.

#' ubestarfm: unbiased spatiotemporal fusion of coarse and fine images
#'
#' Fuses frequent coarse images with occasional fine images into a fine image
#' for every date with a coarse image. The package provides ubESTARFM
#' (Yu et al., 2023), which corrects the bias between the two sensors locally,
#' beside the two earlier methods of its family, ESTARFM (Zhu et al., 2010)
#' and STARFM (Gao et al., 2006), and two ways to fill gaps in an image time
#' series. The Python package of the same name runs on the same C++ kernel
#' and gives the same numbers.
#'
#' Start with [ubestarfm_train()] and [ubestarfm_predict()];
#' [ubestarfm_example_data()] returns five example images.
#'
#' @useDynLib ubestarfm, .registration = TRUE
#' @importFrom Rcpp evalCpp
#'
#' @keywords internal
"_PACKAGE"
