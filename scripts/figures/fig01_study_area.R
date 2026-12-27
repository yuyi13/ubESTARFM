#!/usr/bin/env Rscript
# Script: fig01_study_area.R
# Objective: Draw Fig. 1, the 12 OzFlux sites within Australia and the land cover of their regions.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-27
# Inputs: source_data/fig01_land_cover.tif, source_data/study_sites.csv
# Outputs: outputs/fig01_study_area.png
# Usage: Rscript scripts/figures/fig01_study_area.R
# Dependencies: terra

suppressPackageStartupMessages(library(terra))
source(file.path(dirname(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)), "figure_utils.R"))

sites      <- read_sites()
land_cover <- rast(source_data_path("fig01_land_cover.tif"))

CLASS_NAMES   <- c("Water", "Cropland", "Pasture", "Grassland", "Shrubland", "Woodland", "Urban")
CLASS_COLOURS <- colorRampPalette(
  c("blue3", "lightgoldenrod", "lightgoldenrod3", "navajowhite2", "lemonchiffon", "mediumseagreen", "firebrick4")
)(7)

# Side and distance of the panel letter of each site on the overview map, so
# that neighbouring labels stay apart. Boyagin and Ridgefield share one label.
label_text   <- paste0("(", letters[seq_len(nrow(sites))], ")")
label_offset <- data.frame(
  x = c(0.2, 0.3, 2.0, -2.2, 1.9, NA, -1.6, 1.9, 1.9, -0.8, -1.6, 0),
  y = c(-3.6, 1.6, 0.4, 0.2, 0.2, NA, 0.6, -0.9, -1.0, 1.2, -2.6, 1.5)
)
label_text[1] <- "(a & f)"

# Draw the land cover classes of one extent. The fixed "zlim" keeps one colour
# per class in every panel, also where a region lacks some of the classes.
draw_land_cover <- function(raster, aspect = NA) {
  bounds <- as.vector(ext(raster))
  values <- as.matrix(raster, wide = TRUE)
  values <- t(values[rev(seq_len(nrow(values))), , drop = FALSE])

  image(
    x         = seq(bounds[1], bounds[2], length.out = nrow(values) + 1),
    y         = seq(bounds[3], bounds[4], length.out = ncol(values) + 1),
    z         = values,
    zlim      = c(0.5, 7.5),
    col       = CLASS_COLOURS,
    xlab      = "",
    ylab      = "",
    cex.axis  = 1.3,
    asp       = aspect,
    xaxs      = "i",
    yaxs      = "i",
    useRaster = TRUE
  )
  box()
}

save_png("fig01_study_area.png", width = 3000, height = 1500, res = 144, pointsize = 11, draw = function() {
  layout(
    rbind(c(1, 3, 4, 5, 6), c(1, 7, 8, 9, 10), c(2, 11, 12, 13, 14)),
    widths = c(3.1, 1.25, 1.25, 1.25, 1.25)
  )

  par(mar = c(4, 5, 1, 1), cex = 1)
  draw_land_cover(land_cover, aspect = 1)
  # The outline of the continent follows the edge of the mapped land cover.
  land    <- aggregate(ifel(is.na(land_cover), 0, 1), 5, fun = "max")
  outline <- fillHoles(as.polygons(ifel(land == 1, 1, NA)))
  lines(outline, col = "black", lwd = 1)
  points(sites$lon, sites$lat, pch = 17, col = "red", cex = 1.8)
  text(sites$lon + label_offset$x, sites$lat + label_offset$y, label_text, cex = 1.4)
  mtext("Longitude (\u00B0E)", side = 1, line = 2.6, cex = 1.5)
  mtext("Latitude (\u00B0N)", side = 2, line = 2.8, cex = 1.5)

  # Scale bar at 40 degrees south, where one degree of longitude is about 85 km.
  km_to_degree <- 1 / (111.32 * cos(40 * pi / 180))
  bar_ends     <- 114 + c(0, 500, 1000) * km_to_degree
  rect(bar_ends[1:2], -41.6, bar_ends[2:3], -41.1, col = c("white", "black"))
  text(bar_ends, -40.2, c("0", "500", "1000"), cex = 1.2)
  text(bar_ends[2], -42.6, "km", cex = 1.2)
  arrows(116, -16, 116, -12.4, lwd = 3, length = 0.15)
  text(116, -11.4, "N", cex = 1.5, font = 2)

  # The legend fills the free space below the overview map, so that its
  # classes can be read at the printed size of the figure.
  par(mar = c(0, 1, 0, 1))
  plot.new()
  legend(
    "center",
    legend    = c(CLASS_NAMES, "OzFlux station"),
    title     = "Land cover",
    fill      = c(CLASS_COLOURS, NA),
    border    = c(rep("black", 7), NA),
    pch       = c(rep(NA, 7), 17),
    col       = c(rep(NA, 7), "red"),
    ncol      = 2,
    cex       = 2.2,
    pt.cex    = 3.2,
    x.intersp = 0.9,
    y.intersp = 1.15,
    bty       = "n"
  )

  par(mar = c(2, 2.6, 2, 0.6), pty = "s")
  for (site_index in seq_len(nrow(sites))) {
    region <- ext(unlist(sites[site_index, c("xmn", "xmx", "ymn", "ymx")]))
    draw_land_cover(crop(land_cover, region))
    title(paste0("(", letters[site_index], ") ", sites$sitename[site_index]), cex.main = 1.25)
    points(sites$lon[site_index], sites$lat[site_index], pch = 17, col = "red", cex = 2.4)
  }
})
