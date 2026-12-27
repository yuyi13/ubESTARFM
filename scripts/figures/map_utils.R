#!/usr/bin/env Rscript
# Script: map_utils.R
# Objective: Draw the page of two regions, four products and their enlarged windows shared by Figs 6 and 10.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: None; sourced after figure_utils.R.
# Outputs: Helper functions only.
# Usage: source(file.path(get_script_dir(), "map_utils.R"))
# Dependencies: terra

# Write a panel letter in the upper left corner of the current map.
draw_panel_letter <- function(letter, cex = 2.4) {
  corner <- par("usr")
  text(
    corner[1] + 0.03 * (corner[2] - corner[1]),
    corner[4] - 0.10 * (corner[4] - corner[3]),
    paste0("(", letter, ")"),
    adj = c(0, 0.5),
    cex = cex
  )
}

# Each region is a list with "files" (four products) and "window" (the
# enlarged 0.1 degree square around the tower). The first row of a region shows
# the whole area, the second row the window.
draw_region_page <- function(regions, product_names, limits, ticks) {
  map_panels <- matrix(seq_len(16), nrow = 4, byrow = TRUE)
  layout(cbind(map_panels, 17), widths = c(1, 1, 1, 1, 0.42))
  par(oma = c(2.6, 0.3, 0.3, 0.3), cex = 1)
  letter_index <- 0

  for (region in regions) {
    rasters <- lapply(region$files, read_lst)
    window  <- region$window
    par(mar = c(0.3, 0.3, 0.3, 0.3))

    for (product_index in seq_along(rasters)) {
      draw_lst_map(rasters[[product_index]], limits)
      rect(window[1], window[3], window[2], window[4], lwd = 2.5)

      # Guide lines from the window to the enlarged panel below.
      corner <- par("usr")
      segments(corner[1:2], corner[3], window[1:2], window[3], lty = 2)
      letter_index <- letter_index + 1
      draw_panel_letter(letters[letter_index])
    }

    for (product_index in seq_along(rasters)) {
      draw_lst_map(rasters[[product_index]], limits, extent = terra::ext(window))
      letter_index <- letter_index + 1
      draw_panel_letter(letters[letter_index])
    }
  }

  par(mar = c(1, 0.8, 3.6, 3.2))
  draw_vertical_scale(limits, ticks)

  # Product names below the four columns of maps.
  centres <- (seq_len(4) - 0.5) / 4.42
  mtext(product_names, side = 1, outer = TRUE, at = centres, line = 1, cex = 2)
}
