#!/usr/bin/env Rscript
# Script: benchmark.R
# Objective: Time training and prediction of the three methods in R on the example images.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-21
# Last updated: 2026-12-27
# Inputs: The five example images of the package.
# Outputs: r_benchmark.csv and r_benchmark.md in the output folder.
# Usage: Rscript benchmarks/benchmark.R [--output-dir DIR] [--workers N] [--repeats N]
# Dependencies: R package ubestarfm.

library(ubestarfm)

args <- commandArgs(trailingOnly = TRUE)
value_of <- function(flag, default) {
  index <- match(flag, args)
  if (is.na(index) || index == length(args)) default else args[index + 1L]
}
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE)
output_directory <- value_of(
  "--output-dir",
  file.path(dirname(normalizePath(script_path)), "results")
)
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
workers_requested <- as.integer(value_of("--workers", "4"))
repeats <- as.integer(value_of("--repeats", "3"))

# Shortest of `repeats` run times in seconds.
fastest <- function(expression_function) {
  times <- vapply(
    seq_len(repeats),
    function(index) unname(system.time(expression_function())["elapsed"]),
    numeric(1)
  )
  min(times)
}

images    <- ubestarfm_example_data()
targets   <- images[c("coarse_1", "coarse_target", "coarse_2")]
lst_range <- c(250, 350)
train <- function(method, workers) {
  ubestarfm_train(
    images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
    method = method,
    workers = workers
  )
}

cases <- expand.grid(
  workers = sort(unique(c(1L, workers_requested))),
  method = c("ubestarfm", "estarfm", "starfm"),
  stringsAsFactors = FALSE
)
results <- data.frame(
  method              = cases$method,
  workers             = cases$workers,
  training_seconds    = NA_real_,
  one_date_seconds    = NA_real_,
  three_dates_seconds = NA_real_,
  model_megabytes     = NA_real_
)
for (index in seq_len(nrow(results))) {
  method  <- results$method[index]
  workers <- results$workers[index]
  model   <- train(method, workers)
  results$training_seconds[index] <- fastest(function() train(method, workers))
  results$one_date_seconds[index] <- fastest(function() {
    ubestarfm_predict(model, images$coarse_target, value_range = lst_range, workers = workers)
  })
  results$three_dates_seconds[index] <- fastest(function() {
    ubestarfm_predict_batch(model, targets, value_range = lst_range, workers = workers)
  })
  results$model_megabytes[index] <- as.numeric(object.size(model)) / 1e6
}

utils::write.csv(results, file.path(output_directory, "r_benchmark.csv"), row.names = FALSE)
lines <- c(
  "| Method | Threads | Training (s) | One date (s) | Three dates (s) | Model (MB) |",
  "|---|---|---|---|---|---|",
  sprintf(
    "| %s | %d | %.2f | %.2f | %.2f | %.0f |",
    results$method,
    results$workers,
    results$training_seconds,
    results$one_date_seconds,
    results$three_dates_seconds,
    results$model_megabytes
  )
)
writeLines(lines, file.path(output_directory, "r_benchmark.md"))
writeLines(lines)
