# Script: test-io.R
# Objective: Check that rasters are read as matrices of rows by columns and that grids are compared.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The example images of the package and in-memory rasters.
# Outputs: testthat assertions.
# Usage: Rscript -e 'testthat::test_file("r/tests/testthat/test-io.R", package = "ubestarfm")'
# Dependencies: R packages testthat, terra and ubestarfm.

test_that("the example images are installed with the package", {
  images <- ubestarfm_example_data()

  expect_named(images, c("fine_1", "fine_2", "coarse_1", "coarse_2", "coarse_target"))
  expect_true(all(file.exists(unlist(images))))
})

test_that("single-layer GeoTIFFs load as row-column matrices", {
  input <- ubestarfm_read_raster(ubestarfm_example_data()$coarse_target)

  expect_s4_class(input$raster, "SpatRaster")
  expect_equal(dim(input$values), c(400L, 400L))
  expect_equal(input$values[1, 1], 312.74, tolerance = 1e-4)
  expect_true(all(is.finite(input$values)))
})

test_that("rasters must share one grid", {
  first <- terra::rast(
    nrows = 3,
    ncols = 3,
    xmin = 0,
    xmax = 3,
    ymin = 0,
    ymax = 3
  )
  second <- terra::rast(
    nrows = 4,
    ncols = 3,
    xmin = 0,
    xmax = 3,
    ymin = 0,
    ymax = 4
  )

  expect_error(
    ubestarfm_validate_geometry(list(first, second)),
    "same dimensions, extent, resolution, and CRS"
  )
})

test_that("grids within a tenth of a pixel count as one grid", {
  grid <- function(shift = 0) {
    terra::rast(
      nrows = 3,
      ncols = 4,
      xmin = 400000 + shift,
      xmax = 400400 + shift,
      ymin = 6199700,
      ymax = 6200000,
      crs = "EPSG:32755"
    )
  }

  # Coordinates written by different programs differ in their last digits.
  expect_invisible(ubestarfm_validate_geometry(list(grid(), grid(1e-9))))
  expect_invisible(ubestarfm_validate_geometry(list(grid(), grid(9))))
  expect_error(
    ubestarfm_validate_geometry(list(grid(), grid(11))),
    "same dimensions, extent, resolution, and CRS"
  )
})

test_that("whole numbers, missing values, scale and offset of a file are read", {
  path <- tempfile(fileext = ".tif")
  on.exit(unlink(path), add = TRUE)
  stored <- terra::rast(
    nrows = 2,
    ncols = 3,
    xmin = 0,
    xmax = 3,
    ymin = 0,
    ymax = 2,
    crs = "EPSG:32755"
  )
  # The file stores these whole numbers with a scale of 0.0001 and an offset
  # of 0.5. terra cuts off the digits when it packs a value, so half a step
  # is added before writing.
  whole <- c(508, 3492, NA, 1000, 2000, 3000)
  terra::values(stored) <- whole * 0.0001 + 0.5 + 0.00005
  terra::writeRaster(
    stored,
    path,
    datatype = "INT2S",
    NAflag = -9999,
    scale = 0.0001,
    offset = 0.5
  )
  input <- ubestarfm_read_raster(path)

  expect_equal(as.vector(t(input$values)), whole * 0.0001 + 0.5, tolerance = 1e-12)
})
