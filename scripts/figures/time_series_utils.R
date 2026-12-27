#!/usr/bin/env Rscript
# Script: time_series_utils.R
# Objective: Draw the page of 12 LST time series shared by Figs 9 and S1.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-24
# Last updated: 2026-12-24
# Inputs: None; sourced after figure_utils.R.
# Outputs: Helper functions only.
# Usage: source(file.path(get_script_dir(), "time_series_utils.R"))
# Dependencies: base R

SERIES <- data.frame(
  column = c("in_situ", "modis", "estarfm", "ubestarfm"),
  name   = c("Flux", "MODIS", "ESTARFM", "ubESTARFM"),
  symbol = c(19, 17, 19, 17)
)
SERIES$colour <- c("black", product_colour(SERIES$column[-1]))

# Records without the abnormal values: differences of more than 10 K between
# the tower and MODIS or ubESTARFM, and tower values above 350 K. Records
# without a tower or satellite value stay in the table.
read_series_records <- function() {
  records  <- read_fused_validation()
  abnormal <- abs(records$modis - records$in_situ) > 10 |
    abs(records$ubestarfm - records$in_situ) > 10 |
    records$in_situ > 350
  records[!(abnormal %in% TRUE), ]
}

# Draw the 12 sites. "year_of_site" limits a panel to one year (NULL: the whole
# record); "connect" joins consecutive records by lines.
draw_time_series_page <- function(records, sites, year_of_site = NULL, connect = FALSE, point_size = 0.5) {
  set_panel_layout(3, 4, outer = c(3.4, 4, 0.5, 0.8), inner = c(2.2, 2.6, 2, 0.6))

  for (site_index in seq_len(nrow(sites))) {
    site  <- records[records$sitename == sites$sitename[site_index], ]
    range <- range(site$time)

    if (!is.null(year_of_site)) {
      range <- as.POSIXct(paste0(year_of_site[site_index], c("-01-01", "-12-31")), tz = "GMT")
    }

    plot(site$time, site$in_situ, type = "n", xlim = range, ylim = c(270, 330), xlab = "", ylab = "", xaxt = "n", cex.axis = 1.3)
    title <- paste0("(", letters[site_index], ") ", sites$sitename[site_index])

    if (is.null(year_of_site)) {
      axis.POSIXct(1, site$time, format = "%Y", cex.axis = 1.3)
    } else {
      months <- seq(range[1], by = "2 months", length.out = 6)
      axis.POSIXct(1, at = months, format = "%b", cex.axis = 1.3)
      title <- paste0(title, ", ", year_of_site[site_index])
    }

    for (series_index in seq_len(nrow(SERIES))) {
      points(
        site$time,
        site[[SERIES$column[series_index]]],
        type = ifelse(connect, "o", "p"),
        pch  = SERIES$symbol[series_index],
        col  = SERIES$colour[series_index],
        cex  = point_size
      )
    }

    mtext(title, side = 3, line = 0.3, adj = 0, cex = 1.3)
  }

  mtext("LST (K)", side = 2, outer = TRUE, line = 1.2, cex = 2)

  # One legend below all panels, drawn over an empty figure of the page size.
  par(fig = c(0, 1, 0, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE)
  plot.new()
  legend(
    "bottom",
    legend = SERIES$name,
    pch    = SERIES$symbol,
    col    = SERIES$colour,
    horiz  = TRUE,
    bty    = "n",
    cex    = 1.7,
    pt.cex = 1.7
  )
}
