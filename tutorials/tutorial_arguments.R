# Script: tutorial_arguments.R
# Objective: Read the command-line arguments that the R tutorial scripts share.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-27
# Last updated: 2026-12-27
# Inputs: The arguments --output-dir DIR, --workers N and --quick.
# Outputs: A list with output_dir, workers and quick.
# Usage: Sourced by the tutorial scripts in this folder.
# Dependencies: Base R.

# Folder of the script that Rscript runs.
tutorial_folder <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  # Rscript writes a space in the path as "~+~".
  script_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE)
  dirname(normalizePath(script_path, mustWork = TRUE))
}

tutorial_arguments <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  value_of <- function(flag, default) {
    index <- match(flag, args)
    if (is.na(index)) {
      return(default)
    }
    if (index == length(args)) {
      stop(flag, " must be followed by a value.", call. = FALSE)
    }
    args[index + 1L]
  }
  output_dir <- value_of("--output-dir", file.path(tutorial_folder(), "outputs"))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  list(
    output_dir = normalizePath(output_dir, mustWork = TRUE),
    workers    = as.integer(value_of("--workers", "4")),
    quick      = "--quick" %in% args
  )
}
