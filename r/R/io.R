# Script: io.R
# Objective: Read, check and write single-layer rasters, and locate the example images.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-28
# Inputs: Raster paths, SpatRaster objects, matrices and raster templates.
# Outputs: Raster values as matrices, SpatRaster objects and GeoTIFFs.
# Usage: Internal package module; loaded through the ubestarfm namespace.
# Dependencies: R package terra.

#' Example images
#'
#' Paths of the five example images of the package: land surface temperature
#' (K) around Yanco, New South Wales, on a grid of 400 by 400 pixels of 0.001
#' degrees.
#'
#' @return A named list of file paths: `fine_1`, `fine_2`, `coarse_1` and
#'   `coarse_2` (Landsat and MODIS on 5 February and 8 March 2016), and
#'   `coarse_target` (MODIS on 18 February 2016).
#' @examples
#' ubestarfm_example_data()
#' @export
ubestarfm_example_data <- function() {
  files <- c(
    fine_1        = "Landsat_LST_cloudrm_20160205.tif",
    fine_2        = "Landsat_LST_cloudrm_20160308.tif",
    coarse_1      = "MOD11A1_LST_cloudrm_20160205.tif",
    coarse_2      = "MOD11A1_LST_cloudrm_20160308.tif",
    coarse_target = "MOD11A1_LST_cloudrm_20160218.tif"
  )
  paths <- lapply(files, function(name) {
    system.file("extdata", name, package = "ubestarfm", mustWork = TRUE)
  })
  paths
}

#' Read one raster layer
#'
#' @param x A file path or a `terra::SpatRaster`.
#' @param name Name used in messages.
#'
#' @return A list with the raster and its values as a matrix of rows by
#'   columns.
#' @examples
#' images <- ubestarfm_example_data()
#' fine <- ubestarfm_read_raster(images$fine_1)
#' dim(fine$values)
#' @export
ubestarfm_read_raster <- function(x, name = deparse(substitute(x))) {
  raster <- if (inherits(x, "SpatRaster")) {
    x
  } else {
    terra::rast(x)
  }
  if (terra::nlyr(raster) != 1L) {
    stop(name, " must contain exactly one raster layer.", call. = FALSE)
  }

  values <- terra::values(raster, mat = FALSE)
  values[!is.finite(values)] <- NA_real_
  matrix_values <- matrix(
    values,
    nrow  = terra::nrow(raster),
    ncol  = terra::ncol(raster),
    byrow = TRUE
  )
  list(raster = raster, values = matrix_values)
}

#' Check that rasters share one grid
#'
#' @param rasters A list of `terra::SpatRaster` objects.
#'
#' @return `TRUE`, invisibly, when all grids match.
#' @examples
#' images <- ubestarfm_example_data()
#' rasters <- lapply(images, terra::rast)
#' isTRUE(ubestarfm_validate_geometry(rasters))
#'
#' # A raster on another grid stops with an error.
#' shifted <- terra::shift(rasters$fine_1, dx = 0.01)
#' try(ubestarfm_validate_geometry(list(rasters$fine_1, shifted)))
#' @export
ubestarfm_validate_geometry <- function(rasters) {
  if (length(rasters) < 2L) {
    return(invisible(TRUE))
  }
  reference <- rasters[[1L]]
  compatible <- vapply(
    rasters[-1L],
    function(candidate) {
      terra::compareGeom(
        reference,
        candidate,
        lyrs = FALSE,
        crs = TRUE,
        ext = TRUE,
        rowcol = TRUE,
        res = TRUE,
        stopOnError = FALSE
      )
    },
    logical(1)
  )
  if (!all(compatible)) {
    stop(
      "All rasters must have the same dimensions, extent, resolution, and CRS.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

ubestarfm_matrix_to_raster <- function(values, template) {
  if (!is.matrix(values)) {
    stop("values must be a matrix.", call. = FALSE)
  }
  expected_dimensions <- c(terra::nrow(template), terra::ncol(template))
  if (!all(dim(values) == expected_dimensions)) {
    stop("Matrix dimensions must match the raster template.", call. = FALSE)
  }
  terra::setValues(template, as.vector(t(values)))
}

# Write a raster as a float32 GeoTIFF, complete or not at all: the file is
# written beside its destination and renamed when it is complete.
ubestarfm_write_raster <- function(raster, output_path, overwrite, nodata = NA) {
  output_path <- normalizePath(output_path, winslash = "/", mustWork = FALSE)
  if (file.exists(output_path) && !overwrite) {
    stop("Output already exists: ", output_path, call. = FALSE)
  }
  output_directory <- dirname(output_path)
  if (!dir.exists(output_directory)) {
    created <- dir.create(output_directory, recursive = TRUE)
    if (!created) {
      stop("Could not create output directory: ", output_directory, call. = FALSE)
    }
  }

  temporary_path <- tempfile(
    pattern = paste0(".", basename(output_path), "-"),
    tmpdir  = output_directory,
    fileext = ".tif"
  )
  on.exit(unlink(temporary_path), add = TRUE)
  na_flag <- if (is.numeric(nodata) && length(nodata) == 1L && is.finite(nodata)) {
    nodata
  } else {
    -3.4e38
  }
  terra::writeRaster(
    raster,
    temporary_path,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = na_flag
  )
  if (file.exists(output_path)) {
    unlink(output_path)
  }
  if (!file.rename(temporary_path, output_path)) {
    stop("Could not move the completed raster to: ", output_path, call. = FALSE)
  }
  invisible(output_path)
}
