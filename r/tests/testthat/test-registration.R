# Script: test-registration.R
# Objective: Check that R finds the compiled routines through their registered symbols only.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-28
# Last updated: 2026-12-28
# Inputs: The loaded library of the package.
# Outputs: testthat assertions.
# Usage: Rscript -e 'testthat::test_file("r/tests/testthat/test-registration.R", package = "ubestarfm")'
# Dependencies: R packages testthat and ubestarfm.

test_that("the compiled routines are found through their registered symbols only", {
  # The check of the development version of R for CRAN reads these two
  # settings. R reports the second one from version 4.4.0.
  library_info <- getLoadedDLLs()[["ubestarfm"]]
  expect_false(library_info[["dynamicLookup"]])
  if (getRversion() >= "4.4.0") {
    expect_true(library_info[["forceSymbols"]])
  }
  # In every version of R, a call by name is refused and a call through the
  # symbol answers.
  expect_error(.Call("_ubestarfm_ubestarfm_kernel_version_cpp", PACKAGE = "ubestarfm"))
  expect_match(ubestarfm:::ubestarfm_kernel_version_cpp(), "^[0-9]+[.][0-9]+[.][0-9]+")
})
