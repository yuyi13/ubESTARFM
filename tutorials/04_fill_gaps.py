#!/usr/bin/env python3
"""
Script: 04_fill_gaps.py
Objective: Tutorial 4: fill a gap in the coarse time series, fuse, and mask the filled place again.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: The five example images of the package.
Outputs: 04_filled_20160218.tif, 04_fused_20160218.tif, 04_fused_masked_20160218.tif and 04_fill_gaps.png.
Usage: python tutorials/04_fill_gaps.py [--output-dir DIR] [--workers N] [--quick]
Dependencies: ubestarfm; matplotlib for the figure.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import tutorial_figures

import ubestarfm as ub

LST = (250, 350)


def bias_and_rmsd(values: np.ndarray, reference: np.ndarray) -> tuple[float, float]:
    difference = values - reference
    return float(np.mean(difference)), float(np.sqrt(np.mean(difference**2)))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[2])
    parser.add_argument(
        "--output-dir", type=Path, default=Path(__file__).resolve().parent / "outputs"
    )
    parser.add_argument("--workers", type=int, default=4, help="number of threads")
    parser.add_argument("--quick", action="store_true", help="small window, for the tests")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    images = ub.example_data()

    # The example images are complete. To have a gap whose true values are
    # known, an elliptical "cloud" is cut out of the coarse image of the
    # target date.
    complete = ub.read_raster(images["coarse_target"])
    rows, cols = np.indices(complete.values.shape)
    cloud = ((rows - 210) / 70) ** 2 + ((cols - 240) / 100) ** 2 <= 1
    gappy = ub.read_raster(np.where(cloud, np.nan, complete.values), profile=complete.profile)

    # Step 1: fill the gap through time, pixel by pixel. The coarse images of
    # 5 February and 8 March lie 13 and 19 days from the target date, so the
    # limit is set to 30 days.
    series = [images["coarse_1"], gappy, images["coarse_2"]]
    dates = ["2016-02-05", "2016-02-18", "2016-03-08"]
    filled = ub.fill_gaps(series, dates, method="linear", limit=30, workers=args.workers)[1]
    ub.write_raster(filled, args.output_dir / "04_filled_20160218.tif", overwrite=True)
    bias, rmsd = bias_and_rmsd(filled.values[cloud], complete.values[cloud])
    print(f"Pixels in the gap: {cloud.sum()} of {cloud.size}")
    print(f"Filled against removed values: bias {bias:+.2f} K, RMSD {rmsd:.2f} K")

    # The Savitzky-Golay filter takes the same series. Three dates leave it
    # nothing to smooth, so it returns the linear values here; it is meant
    # for a longer series, such as daily images:
    #   ub.fill_gaps(daily_images, daily_dates, method="savgol",
    #                window_length=7, polyorder=2, limit=8)
    smooth = ub.fill_gaps(series, dates, method="savgol", window_length=7, polyorder=2, limit=30)[1]
    largest = np.max(np.abs(smooth.values[cloud] - filled.values[cloud]))
    print(f"Savitzky-Golay against linear in the gap: largest difference {largest:.1e} K")

    # Step 2: fuse with the filled image, and with the gap left open.
    model = ub.train(
        images["fine_1"],
        images["fine_2"],
        images["coarse_1"],
        images["coarse_2"],
        window_radius=3 if args.quick else 25,
        workers=args.workers,
    )
    fused = ub.predict(
        model,
        filled,
        value_range=LST,
        output_path=args.output_dir / "04_fused_20160218.tif",
        overwrite=True,
        workers=args.workers,
    )
    open_gap = ub.predict(model, gappy, value_range=LST, workers=args.workers)

    # Step 3: where the fused image should hold observed values only, mask
    # the filled place again.
    masked = ub.read_raster(np.where(cloud, np.nan, fused.values), profile=fused.profile)
    ub.write_raster(masked, args.output_dir / "04_fused_masked_20160218.tif", overwrite=True)
    print(f"Fused pixels with the gap left open: {np.isfinite(open_gap.values).sum()}")
    print(f"Fused pixels with the gap filled:    {np.isfinite(fused.values).sum()}")
    print(f"Fused pixels after masking:          {np.isfinite(masked.values).sum()}")

    # How the filling changes the fused pixels beside the gap, against the
    # fusion of the complete coarse image.
    reference = ub.predict(model, complete, value_range=LST, workers=args.workers).values
    edge = 5
    # Pixels outside the gap that lie within `edge` pixels of it.
    gap_rows, gap_cols = np.nonzero(cloud)
    near = np.zeros_like(cloud)
    for shift_row in range(-edge, edge + 1):
        for shift_col in range(-edge, edge + 1):
            if shift_row**2 + shift_col**2 <= edge**2:
                near[
                    np.clip(gap_rows + shift_row, 0, cloud.shape[0] - 1),
                    np.clip(gap_cols + shift_col, 0, cloud.shape[1] - 1),
                ] = True
    near &= ~cloud
    for name, values in (("gap filled", fused.values), ("gap left open", open_gap.values)):
        bias, rmsd = bias_and_rmsd(values[near], reference[near])
        print(f"Within {edge} pixels of the gap, {name}: bias {bias:+.2f} K, RMSD {rmsd:.2f} K")

    if tutorial_figures.matplotlib_is_available():
        figure = tutorial_figures.draw_maps(
            [
                ("MODIS with a gap", gappy),
                ("Gap filled", filled),
                ("Fused", fused),
                ("Fused, masked", masked),
            ],
            args.output_dir / "04_fill_gaps.png",
            limits=(300, 322),
        )
        print(f"Figure: {figure}")


if __name__ == "__main__":
    main()
