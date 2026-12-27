#!/usr/bin/env python3
"""
Script: 03_compare_methods.py
Objective: Tutorial 3: run STARFM, ESTARFM and ubESTARFM on the same images and compare them.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: The five example images of the package.
Outputs: One fused GeoTIFF per method, 03_summary.csv and 03_compare_methods.png in the output folder.
Usage: python tutorials/03_compare_methods.py [--output-dir DIR] [--workers N] [--quick]
Dependencies: ubestarfm; matplotlib for the figure.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import tutorial_figures

import ubestarfm as ub

NAMES = {"starfm": "STARFM", "estarfm": "ESTARFM", "ubestarfm": "ubESTARFM"}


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
    coarse = ub.read_raster(images["coarse_target"])

    # The three methods take the same images and the same value range. Each
    # one keeps the defaults of its source; `ub.DEFAULT_OPTIONS` lists them.
    fused = {}
    for method in NAMES:
        model = ub.train(
            images["fine_1"],
            images["fine_2"],
            images["coarse_1"],
            images["coarse_2"],
            method=method,
            window_radius=3 if args.quick else 25,
            workers=args.workers,
        )
        fused[method] = ub.predict(
            model,
            images["coarse_target"],
            value_range=(250, 350),
            output_path=args.output_dir / f"03_{method}_20160218.tif",
            overwrite=True,
            workers=args.workers,
        )

    # The example has no independent observation of the target date, so the
    # table describes how the methods differ; it does not rank them.
    lines = ["method,mean_K,mean_minus_coarse_K,standard_deviation_K"]
    print(f"{'Method':<10} {'Mean (K)':>9} {'Mean minus coarse (K)':>22} {'SD (K)':>7}")
    for method, name in NAMES.items():
        values = fused[method].values
        mean = np.nanmean(values)
        offset = np.nanmean(values - coarse.values)
        spread = np.nanstd(values)
        print(f"{name:<10} {mean:>9.2f} {offset:>22.2f} {spread:>7.2f}")
        lines.append(f"{method},{mean:.4f},{offset:.4f},{spread:.4f}")
    (args.output_dir / "03_summary.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    if tutorial_figures.matplotlib_is_available():
        figure = tutorial_figures.draw_maps(
            [("MODIS, 18 Feb", coarse)] + [(name, fused[method]) for method, name in NAMES.items()],
            args.output_dir / "03_compare_methods.png",
            limits=(300, 322),
        )
        print(f"Figure: {figure}")


if __name__ == "__main__":
    main()
