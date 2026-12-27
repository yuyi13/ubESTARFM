"""
Script: starfm_oracle.py
Objective: Predict one pixel with STARFM in plain NumPy, as a reference for the kernel.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: One or two pairs of training arrays, one target array, a pixel and the settings.
Outputs: The prediction of that pixel.
Usage: Imported by tests/test_starfm.py.
Dependencies: numpy.

The function is written from the equations of Gao et al. (2006) with the
choices of the reference implementation that docs/algorithms.md lists. It
shares no code with the C++ kernel.
"""

from __future__ import annotations

import numpy as np

from .common import standard_deviation


def tolerances(fine: list[np.ndarray], n_classes: float) -> list[float]:
    """Threshold of similarity of every pair: 2 * sd / n_classes over the image.

    The standard deviation divides by n and covers every pixel of the fine
    image that has a value.
    """
    return [
        standard_deviation(image[np.isfinite(image)], ddof=0) * 2.0 / n_classes for image in fine
    ]


def predict_pixel(
    fine,
    coarse,
    target,
    row,
    col,
    *,
    radius,
    tolerance,
    strict,
    temporal_weight,
    fine_uncertainty,
    coarse_uncertainty,
    scale,
):
    """Return the prediction of the pixel at (row, col).

    `fine` and `coarse` are lists with one array per pair, and `tolerance`
    holds one threshold per pair.
    """
    valid = np.isfinite(target)
    for image in (*fine, *coarse):
        valid &= np.isfinite(image)
    if not valid[row, col]:
        return np.nan
    rows, cols = target.shape
    window = (
        slice(max(0, row - radius), min(rows, row + radius + 1)),
        slice(max(0, col - radius), min(cols, col + radius + 1)),
    )
    window_rows, window_cols = np.mgrid[window]
    window_valid = valid[window]

    sigma_temporal = np.sqrt(2.0) * coarse_uncertainty * scale
    sigma_spectral = np.hypot(fine_uncertainty, coarse_uncertainty) * scale
    sigma_combined = np.hypot(sigma_spectral, sigma_temporal)
    temporal_limit = min(
        abs(c[row, col] - target[row, col]) * scale + sigma_temporal for c in coarse
    )
    spectral_limit = min(
        abs(f[row, col] - c[row, col]) * scale + sigma_spectral for f, c in zip(fine, coarse)
    )
    distance = 1.0 + np.hypot(window_rows - row, window_cols - col) / (radius + 0.5)

    numerator = 0.0
    denominator = 0.0
    found = False
    for f, c, tol in zip(fine, coarse, tolerance):
        temporal = np.abs(c[window] - target[window]) * scale
        spectral = np.abs(f[window] - c[window]) * scale
        with np.errstate(invalid="ignore"):
            similar = window_valid & (np.abs(f[window] - f[row, col]) < tol)
            if strict:
                better = (temporal < temporal_limit) & (spectral < spectral_limit)
            else:
                better = (temporal < temporal_limit) | (spectral < spectral_limit)
        keep = similar & better
        product = (1.0 + (temporal if temporal_weight else 0.0)) * (1.0 + spectral)
        weight = np.where(product >= sigma_combined, 1.0 / (distance * product), 1.0)
        local = f[window] + target[window] - c[window]
        numerator += np.sum((weight * local)[keep])
        denominator += np.sum(weight[keep])
        found = found or bool(keep.any())
    if found:
        return numerator / denominator
    return float(
        np.mean([f[row, col] + target[row, col] - c[row, col] for f, c in zip(fine, coarse)])
    )
