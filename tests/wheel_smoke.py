"""
Script: wheel_smoke.py
Objective: Check an installed copy of the package with one fusion per method and one gap filling.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: The example images of the installed package.
Outputs: One line per check on standard output; a failed check raises an error.
Usage: python tests/wheel_smoke.py (from any folder, after the package was installed)
Dependencies: ubestarfm and its dependencies numpy and rasterio.
"""

from __future__ import annotations

import numpy as np

import ubestarfm as ub
from ubestarfm import _core


def main() -> None:
    images = ub.example_data()
    coarse_target = ub.read_raster(images["coarse_target"])
    coarse_mean = float(np.nanmean(coarse_target.values))
    print(f"ubestarfm {ub.__version__}, kernel {_core.kernel_version}")

    # A small window keeps the check short; 2 workers exercise the threads.
    for method in ub.METHODS:
        if method == "starfm":
            model = ub.train(
                fine_1=images["fine_1"],
                coarse_1=images["coarse_1"],
                method=method,
                window_radius=5,
                workers=2,
            )
        else:
            model = ub.train(
                images["fine_1"],
                images["fine_2"],
                images["coarse_1"],
                images["coarse_2"],
                method=method,
                window_radius=5,
                workers=2,
            )
        fused = ub.predict(model, images["coarse_target"], value_range=(250, 350), workers=2)
        values = fused.values[np.isfinite(fused.values)]
        if values.size < 0.9 * fused.values.size:
            raise SystemExit(
                f"{method}: only {values.size} of {fused.values.size} pixels have a value"
            )
        if values.min() < 250 or values.max() > 350:
            raise SystemExit(f"{method}: values outside the stated range of 250 to 350 K")
        # The 3 methods stay within a few kelvin of the coarse image of the target date.
        if abs(float(values.mean()) - coarse_mean) > 10:
            raise SystemExit(f"{method}: mean {values.mean():.2f} K against {coarse_mean:.2f} K")
        print(f"{method}: {values.size} pixels, mean {values.mean():.3f} K")

    # A gap in the middle image is filled from its 2 neighbours in time.
    series = [ub.read_raster(images[name]) for name in ("fine_1", "fine_2")]
    middle = ub.RasterData(
        values=np.full_like(series[0].values, np.nan), profile=dict(series[0].profile)
    )
    filled = ub.fill_gaps([series[0], middle, series[1]], dates=[0, 8, 16], limit=None)
    expected = 0.5 * (series[0].values + series[1].values)
    both = np.isfinite(expected)
    if not np.allclose(filled[1].values[both], expected[both], rtol=0, atol=1e-9):
        raise SystemExit("fill_gaps: the filled image differs from the mean of its neighbours")
    print(f"fill_gaps: {int(both.sum())} pixels filled")


if __name__ == "__main__":
    main()
