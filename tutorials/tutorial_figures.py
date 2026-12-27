"""
Script: tutorial_figures.py
Objective: Draw the map figures of the tutorials in one style.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: Raster values with their profiles, panel titles and colour limits.
Outputs: PNG figures.
Usage: Imported by the tutorial scripts in this folder.
Dependencies: matplotlib and numpy.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

FONT_SIZE = 8  # every ordinary text, in points
TITLE_SIZE = 12  # panel names
MISSING_COLOUR = "#D9D9D9"
# Colour ramp of the land surface temperature maps of Yu et al. (2023),
# without its white end, which would read as missing data.
LST_COLOURS = ["darkblue", "blue", "cyan", "yellow", "orange", "red", "darkred"]
# A panel shows the key of missing data when this share of it is missing.
MISSING_SHARE_FOR_KEY = 0.0005


def matplotlib_is_available() -> bool:
    """Return whether the figures can be drawn."""
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        return False
    return True


def draw_maps(panels, path, limits, label="Land surface temperature (K)", colours=None):
    """Draw maps side by side with one colour bar below them.

    `panels` is a list of (title, RasterData). Every map uses the limits
    `limits`, so that the panels can be compared; missing pixels are grey.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator

    plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
    plt.rcParams["font.size"] = FONT_SIZE
    colour_map = LinearSegmentedColormap.from_list("ramp", colours or LST_COLOURS, N=64)
    colour_map.set_bad(MISSING_COLOUR)

    count = len(panels)
    panel_size = 1.75
    left, right, gutter = 0.55, 0.15, 0.22
    bottom, top = 0.95, 0.38
    width = left + count * panel_size + (count - 1) * gutter + right
    height = bottom + panel_size + top
    figure = plt.figure(figsize=(width, height))
    image = None
    has_missing = False
    for index, (title, raster) in enumerate(panels):
        axis = figure.add_axes(
            [
                (left + index * (panel_size + gutter)) / width,
                bottom / height,
                panel_size / width,
                panel_size / height,
            ]
        )
        transform = raster.profile["transform"]
        rows, cols = raster.values.shape
        extent = (
            transform.c,
            transform.c + cols * transform.a,
            transform.f + rows * transform.e,
            transform.f,
        )
        values = np.ma.masked_invalid(raster.values)
        has_missing = has_missing or values.mask.mean() >= MISSING_SHARE_FOR_KEY
        image = axis.imshow(
            values,
            extent=extent,
            cmap=colour_map,
            vmin=limits[0],
            vmax=limits[1],
            interpolation="nearest",
        )
        axis.set_title(f"({chr(97 + index)}) {title}", loc="left", fontsize=TITLE_SIZE, pad=5)
        # Two ticks per axis, away from the corners.
        x_ticks = np.round(np.linspace(extent[0], extent[1], 5)[[1, 3]], 2)
        y_ticks = np.round(np.linspace(extent[2], extent[3], 5)[[1, 3]], 2)
        axis.set_xticks(x_ticks, [f"{value:.1f}°E" for value in x_ticks])
        axis.set_yticks(y_ticks, [f"{-value:.1f}°S" for value in y_ticks] if index == 0 else [])
        axis.tick_params(length=2.5, width=0.6)
        for spine in axis.spines.values():
            spine.set_linewidth(0.9)
            spine.set_edgecolor("black")

    bar_width = min(3.2, 0.6 * width)
    bar_axis = figure.add_axes(
        [
            (width - bar_width) / 2 / width,
            0.42 / height,
            bar_width / width,
            0.11 / height,
        ]
    )
    bar = figure.colorbar(image, cax=bar_axis, orientation="horizontal")
    bar.locator = MaxNLocator(nbins=6, steps=[1, 2, 5, 10])
    bar.update_ticks()
    bar.set_label(label, fontsize=FONT_SIZE, labelpad=3)
    bar.ax.tick_params(length=2.5, width=0.6)
    bar.outline.set_linewidth(0.6)
    if has_missing:
        figure.legend(
            handles=[
                Patch(facecolor=MISSING_COLOUR, edgecolor="black", linewidth=0.6, label="No data")
            ],
            loc="lower left",
            bbox_to_anchor=((width + bar_width) / 2 / width + 0.03, 0.36 / height),
            frameon=False,
            handlelength=1.2,
            handleheight=1.0,
        )
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=300)
    plt.close(figure)
    return path
