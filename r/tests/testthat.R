# Script: testthat.R
# Objective: Run the tests of the R package ubestarfm.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The installed package ubestarfm and the tests in tests/testthat.
# Outputs: The results of the tests.
# Usage: Run by R CMD check, or from r/: Rscript tests/testthat.R
# Dependencies: R packages testthat and ubestarfm.

library(testthat)
library(ubestarfm)

test_check("ubestarfm")
