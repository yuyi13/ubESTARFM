#!/usr/bin/env python3
"""
Script: 02_fuse_many_dates.py
Objective: Tutorial 2: train once, predict several target dates, and reuse a saved model.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: The five example images of the package.
Outputs: Three fused GeoTIFFs, 02_model.npz and 02_fuse_many_dates.png in the output folder.
Usage: python tutorials/02_fuse_many_dates.py [--output-dir DIR] [--workers N] [--quick]
Dependencies: ubestarfm; matplotlib for the figure.
"""

from __future__ import annotations

import argparse
import time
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
    images = ub.example_data()

    # Step 1: train once. The search for similar pixels depends only on the
    # training dates, so one model serves every target date between them.
    started = time.perf_counter()
    model = ub.train(
        images["fine_1"],
        images["fine_2"],
        images["coarse_1"],
        images["coarse_2"],
        window_radius=3 if args.quick else 25,
        workers=args.workers,
    )
    print(f"Training: {time.perf_counter() - started:.2f} s, model of {model.nbytes / 1e6:.0f} MB")

    # Step 2: predict a batch of dates. The example holds three coarse images:
    # the two training dates and the date between them.
    dates = {"20160205": "coarse_1", "20160218": "coarse_target", "20160308": "coarse_2"}
    started = time.perf_counter()
    fused = ub.predict_batch(
        model,
        [images[name] for name in dates.values()],
        value_range=(250, 350),
        output_paths=[args.output_dir / f"02_fused_{date}.tif" for date in dates],
        overwrite=True,
        workers=args.workers,
    )
    print(f"Prediction of {len(fused)} dates: {time.perf_counter() - started:.2f} s")

    # On a training date the fused image is the fine image of that date after
    # the local bias correction: the detail of the fine image at the level of
    # the coarse image.
    for date, name, prediction in zip(dates, dates.values(), fused, strict=True):
        coarse = ub.read_raster(images[name]).values
        print(
            f"{date}: fused mean {np.nanmean(prediction.values):.2f} K, "
            f"coarse mean {np.nanmean(coarse):.2f} K"
        )

    # Step 3: save the model and predict in a later session.
    model_path = ub.save_model(model, args.output_dir / "02_model.npz")
    reloaded = ub.load_model(model_path)
    again = ub.predict(
        reloaded, images["coarse_target"], value_range=(250, 350), workers=args.workers
    )
    same = np.array_equal(again.values, fused[1].values, equal_nan=True)
    print(
        f"Saved model: {model_path.stat().st_size / 1e6:.0f} MB; same prediction after loading: {same}"
    )

    if tutorial_figures.matplotlib_is_available():
        figure = tutorial_figures.draw_maps(
            [
                ("Fused, 5 Feb", fused[0]),
                ("Fused, 18 Feb", fused[1]),
                ("Fused, 8 Mar", fused[2]),
            ],
            args.output_dir / "02_fuse_many_dates.png",
            limits=(300, 322),
        )
        print(f"Figure: {figure}")


if __name__ == "__main__":
    main()
