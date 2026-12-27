#!/usr/bin/env python3
"""
Script: benchmark.py
Objective: Time training and prediction of the three methods in Python on the example images.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: The five example images of the package.
Outputs: python_benchmark.json and python_benchmark.md in the output folder.
Usage: python benchmarks/benchmark.py [--output-dir DIR] [--workers N] [--repeats N]
Dependencies: ubestarfm.
"""

from __future__ import annotations

import argparse
import json
import platform
import time
from pathlib import Path

import ubestarfm as ub

LST = (250, 350)


def fastest(function, repeats: int) -> float:
    """Return the shortest of `repeats` run times in seconds."""
    times = []
    for _ in range(repeats):
        started = time.perf_counter()
        function()
        times.append(time.perf_counter() - started)
    return min(times)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[2])
    parser.add_argument(
        "--output-dir", type=Path, default=Path(__file__).resolve().parent / "results"
    )
    parser.add_argument("--workers", type=int, default=4, help="number of threads")
    parser.add_argument("--repeats", type=int, default=3, help="runs per measurement")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    images = ub.example_data()
    pair = [images[name] for name in ("fine_1", "fine_2", "coarse_1", "coarse_2")]
    targets = [images[name] for name in ("coarse_1", "coarse_target", "coarse_2")]
    results = []
    for method in ub.METHODS:
        for workers in sorted({1, args.workers}):
            model = ub.train(*pair, method=method, workers=workers)
            results.append(
                {
                    "method": method,
                    "workers": workers,
                    "training_seconds": fastest(
                        lambda method=method, workers=workers: ub.train(
                            *pair, method=method, workers=workers
                        ),
                        args.repeats,
                    ),
                    "one_date_seconds": fastest(
                        lambda model=model, workers=workers: ub.predict(
                            model, targets[1], value_range=LST, workers=workers
                        ),
                        args.repeats,
                    ),
                    "three_dates_seconds": fastest(
                        lambda model=model, workers=workers: ub.predict_batch(
                            model, targets, value_range=LST, workers=workers
                        ),
                        args.repeats,
                    ),
                    "model_megabytes": model.nbytes / 1e6,
                }
            )

    report = {
        "language": f"Python {platform.python_version()}",
        "package": ub.__version__,
        "machine": platform.processor() or platform.machine(),
        "image": "400 x 400 pixels, window of 51 x 51 pixels",
        "results": results,
    }
    (args.output_dir / "python_benchmark.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )

    lines = [
        "| Method | Threads | Training (s) | One date (s) | Three dates (s) | Model (MB) |",
        "|---|---|---|---|---|---|",
    ]
    for row in results:
        lines.append(
            f"| {row['method']} | {row['workers']} | {row['training_seconds']:.2f} | "
            f"{row['one_date_seconds']:.2f} | {row['three_dates_seconds']:.2f} | "
            f"{row['model_megabytes']:.0f} |"
        )
    (args.output_dir / "python_benchmark.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
