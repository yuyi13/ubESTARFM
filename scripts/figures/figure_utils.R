#!/usr/bin/env Rscript
# Script: figure_utils.R
# Objective: Provide the shared paths, colours, sites and drawing helpers used by every ubESTARFM figure script.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: None; the figure scripts source this file and read their own inputs from scripts/figures/source_data/.
# Outputs: Helper functions only; figures are written by save_png() into scripts/figures/outputs/.
# Usage: source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "figure_utils.R"))
# Dependencies: base R; terra for the raster helpers

# Locate the folder of the running figure script, so that every path works
# whatever the working directory of the caller.
get_script_dir <- function() {
  args     <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)

  if (length(file_arg) == 0) {
    stop("Run the figure scripts with Rscript, for example: Rscript scripts/figures/fig07_fused_lst_against_insitu.R")
  }

  # Rscript writes a space in a path as "~+~", which has to be undone here.
  script <- gsub("~+~", " ", sub("^--file=", "", file_arg[1]), fixed = TRUE)
  dirname(normalizePath(script, winslash = "/", mustWork = TRUE))
}

# Return the path of a source data file and stop early with a clear message
# when it is missing, because a missing input is the most likely failure.
source_data_path <- function(...) {
  path <- file.path(get_script_dir(), "source_data", ...)

  if (!file.exists(path)) {
    stop("Missing source data file: ", path)
  }

  path
}

# Return the output path of a figure; outputs/ is ignored by Git, so running a
# script never changes a tracked file.
output_path <- function(file_name) {
  output_dir <- file.path(get_script_dir(), "outputs")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  file.path(output_dir, file_name)
}

# Open a PNG device, run the drawing function and always close the device,
# even when drawing fails. Cairo is used where R has it, because it writes the
# exact sRGB colours of the palettes.
save_png <- function(file_name, width, height, draw, pointsize = 12, res = NA, family = "Arial") {
  path        <- output_path(file_name)
  bitmap_type <- ifelse(isTRUE(capabilities("cairo")), "cairo", getOption("bitmapType"))

  grDevices::png(
    filename  = path,
    width     = width,
    height    = height,
    pointsize = pointsize,
    res       = res,
    family    = family,
    type      = bitmap_type
  )
  on.exit(grDevices::dev.off(), add = TRUE)

  draw()
  message("Wrote ", path)
  invisible(path)
}

# Colours of the published figures (the NEJM palette of ggsci). One product
# keeps one colour in every figure.
PRODUCT_COLOURS <- c(
  modis          = "#BC3C29",
  landsat        = "#0072B5",
  ubestarfm      = "#E18727",
  estarfm        = "#20854E",
  ubestarfm_fine = "#7876B1",
  long           = "#6F99AD",
  tsharp         = "#FFDC91",
  himawari       = "#EE4C97"
)

# Return the colour of a product with the transparency of the published figure.
product_colour <- function(product, alpha = 0.8) {
  grDevices::adjustcolor(PRODUCT_COLOURS[product], alpha.f = alpha)
}

# Colour ramp of the temperature maps.
temperature_ramp <- grDevices::colorRampPalette(
  c("white", "darkblue", "darkblue", "blue", "cyan", "yellow", "orange", "red", "darkred")
)

# Read the 12 OzFlux sites in the alphabetical order of the paper.
read_sites <- function() {
  sites <- read.csv(source_data_path("study_sites.csv"))
  sites[order(sites$sitename), ]
}

# Read the evaluation records of the fused LST and mark the records of the
# training dates: a record belongs to a training date when it falls within two
# hours of the Landsat overpass at 10:30 local time.
read_fused_validation <- function() {
  records <- read.csv(source_data_path("fig05_fig09_validation_fused_modis.csv"))
  dates   <- read.csv(source_data_path("training_dates.csv"))
  sites   <- read_sites()

  records$time     <- as.POSIXct(records$time_GMT, format = "%Y-%m-%d %H:%M", tz = "GMT")
  records$training <- FALSE

  for (site_index in seq_len(nrow(sites))) {
    site      <- sites$sitename[site_index]
    rows      <- which(records$sitename == site)
    overpass  <- as.POSIXct(
      paste(dates$date[dates$sitename == site], "10:30"),
      format = "%Y-%m-%d %H:%M",
      tz     = sites$timezone[site_index]
    )
    seconds   <- as.numeric(records$time[rows])
    in_window <- vapply(
      seconds,
      function(value) any(abs(value - as.numeric(overpass)) < 7200),
      logical(1)
    )
    records$training[rows] <- in_window
  }

  records
}

# Keep the records that enter the evaluation against the towers: training dates
# are excluded, all products are present, and records with a difference of more
# than 10 K between the tower and MODIS or ubESTARFM are treated as abnormal.
select_evaluation_records <- function(records) {
  kept     <- records[!records$training, ]
  complete <- complete.cases(kept[, c("in_situ", "modis", "estarfm", "ubestarfm")])
  kept     <- kept[complete, ]
  abnormal <- abs(kept$modis - kept$in_situ) > 10 | abs(kept$ubestarfm - kept$in_situ) > 10
  kept[!abnormal, ]
}

# Bias, unbiased RMSE (the standard deviation of the differences) and the
# Pearson correlation, as defined in Section 3.3 of the paper.
calculate_metrics <- function(estimate, reference) {
  c(
    bias   = mean(estimate - reference),
    ubrmse = sd(estimate - reference),
    r      = cor(estimate, reference)
  )
}

# Write a fitted line as the published figures do.
format_line <- function(fit) {
  coefficients <- round(unname(coef(fit)), 2)
  sign         <- ifelse(coefficients[1] < 0, "-", "+")
  paste0("y = ", coefficients[2], "x ", sign, " ", abs(coefficients[1]))
}

# Draw a fitted line over the range of its data only.
draw_fitted_line <- function(fit, x, colour) {
  ends <- range(x)
  lines(ends, coef(fit)[1] + coef(fit)[2] * ends, col = colour, lwd = 3, lty = 2)
}

# Set up a page of panels with outer margins for the shared axis titles.
set_panel_layout <- function(rows, columns, outer = c(4, 4, 0.5, 0.5), inner = c(2, 2.5, 2, 0.5)) {
  par(mfrow = c(rows, columns), mar = inner, oma = outer, cex = 1)
}

# Write the shared axis titles in the outer margins.
draw_shared_titles <- function(x_title, y_title, cex = 2.2) {
  mtext(x_title, side = 1, outer = TRUE, line = 2, cex = cex)
  mtext(y_title, side = 2, outer = TRUE, line = 1.2, cex = cex)
}

# Read an LST raster of the release: 0.01 K steps, 65535 is missing.
read_lst <- function(file_name) {
  terra::rast(source_data_path(file_name)) / 100
}

# Draw one temperature map without axes. Values beyond the colour scale take
# its end colours, so that no valid pixel is mistaken for a gap.
draw_lst_map <- function(raster, limits, extent = NULL) {
  if (!is.null(extent)) {
    raster <- terra::crop(raster, extent)
  }

  bounds  <- as.vector(terra::ext(raster))
  clamped <- terra::clamp(raster, limits[1], limits[2], values = TRUE)
  values  <- terra::as.matrix(clamped, wide = TRUE)
  # image() draws from the lower left corner, whereas a raster starts at the upper left.
  values  <- t(values[rev(seq_len(nrow(values))), , drop = FALSE])

  image(
    x         = seq(bounds[1], bounds[2], length.out = nrow(values) + 1),
    y         = seq(bounds[3], bounds[4], length.out = ncol(values) + 1),
    z         = values,
    zlim      = limits,
    col       = temperature_ramp(64),
    xaxt      = "n",
    yaxt      = "n",
    xlab      = "",
    ylab      = "",
    useRaster = TRUE
  )
  box()
}

# Draw the vertical colour scale of the temperature maps in its own panel.
draw_vertical_scale <- function(limits, ticks, cex = 2) {
  steps <- seq(limits[1], limits[2], length.out = 65)
  plot.new()
  plot.window(xlim = c(0, 1), ylim = limits, xaxs = "i", yaxs = "i")
  rect(0, steps[-65], 0.45, steps[-1], col = temperature_ramp(64), border = NA)
  rect(0, limits[1], 0.45, limits[2])
  axis(4, at = ticks, pos = 0.45, las = 1, cex.axis = cex)
  mtext("(K)", side = 3, line = 0.9, at = 0.3, cex = cex)
}
