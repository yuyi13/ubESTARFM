#!/usr/bin/env python3
"""
Script: 01_fuse_one_date.py
Objective: Tutorial 1: train ubESTARFM on two dates and predict the fine image of one target date.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: The five example images of the package.
Outputs: 01_fused_20160218.tif and 01_fuse_one_date.png in the output folder.
Usage: python tutorials/01_fuse_one_date.py [--output-dir DIR] [--workers N] [--quick]
Dependencies: ubestarfm; matplotlib for the figure.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import tutorial_figures

import ubestarfm as ub


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[2])
    parser.add_argument(
        "--output-dir", type=Path, default=Path(__file__).resolve().parent / "outputs"
    )
    parser.add_argument("--workers", type=int, default=4, help="number of threads")
    parser.add_argument("--quick", action="store_true", help="small window, for the tests")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    # Landsat (fine) and MODIS (coarse) land surface temperature on 5 February
    # and 8 March 2016, and MODIS on the target date, 18 February 2016.
    images = ub.example_data()

    # Step 1: train on the two dates that have a fine and a coarse image.
    model = ub.train(
        images["fine_1"],
        images["fine_2"],
        images["coarse_1"],
        images["coarse_2"],
        window_radius=3 if args.quick else 25,
        workers=args.workers,
    )

    # Step 2: predict the fine image of the target date. value_range is the
    # plausible range of the variable, here kelvin.
    fused = ub.predict(
        model,
        images["coarse_target"],
        value_range=(250, 350),
        output_path=args.output_dir / "01_fused_20160218.tif",
        overwrite=True,
        workers=args.workers,
    )

    coarse = ub.read_raster(images["coarse_target"])
    print(f"Fused image: {fused.values.shape[0]} x {fused.values.shape[1]} pixels")
    print(f"Mean of the coarse image: {np.nanmean(coarse.values):.2f} K")
    print(f"Mean of the fused image:  {np.nanmean(fused.values):.2f} K")
    print(f"Standard deviation, coarse: {np.nanstd(coarse.values):.2f} K")
    print(f"Standard deviation, fused:  {np.nanstd(fused.values):.2f} K")

    if tutorial_figures.matplotlib_is_available():
        figure = tutorial_figures.draw_maps(
            [
                ("Landsat, 5 Feb", ub.read_raster(images["fine_1"])),
                ("MODIS, 18 Feb", coarse),
                ("Fused, 18 Feb", fused),
                ("Landsat, 8 Mar", ub.read_raster(images["fine_2"])),
            ],
            args.output_dir / "01_fuse_one_date.png",
            limits=(300, 322),
        )
        print(f"Figure: {figure}")


if __name__ == "__main__":
    main()
