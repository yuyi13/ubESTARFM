"""
Script: estarfm_oracle.py
Objective: Predict one pixel with ESTARFM or ubESTARFM in plain NumPy, as a reference for the kernel.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: Four training arrays, one target array, a pixel and the settings of the method.
Outputs: The prediction of that pixel and the conversion coefficient that was used.
Usage: Imported by tests/test_estarfm.py.
Dependencies: numpy and scipy.

The function is written from the equations of Zhu et al. (2010) and Yu et al.
(2023) with the constants of the published codes. It shares no code with the
C++ kernel: it searches the similar pixels itself and takes the significance
of the regression from SciPy.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

from .common import standard_deviation


def patch_thresholds(fine: np.ndarray, patch_size: int, n_classes: float) -> np.ndarray:
    """Threshold of similarity of every pixel: 2 * sd / n_classes of its patch."""
    rows, cols = fine.shape
    thresholds = np.empty((rows, cols))
    for row_start in range(0, rows, patch_size):
        for col_start in range(0, cols, patch_size):
            block = (
                slice(row_start, row_start + patch_size),
                slice(col_start, col_start + patch_size),
            )
            values = fine[block][np.isfinite(fine[block])]
            thresholds[block] = standard_deviation(values, ddof=1) * 2.0 / n_classes
    return thresholds


def predict_pixel(
    fine_1,
    fine_2,
    coarse_1,
    coarse_2,
    target,
    row,
    col,
    *,
    radius,
    threshold_1,
    threshold_2,
    bias_correction,
    conversion,
    min_change,
    rule,
    value_range,
    details=None,
):
    """Return (prediction, conversion coefficient) of the pixel at (row, col).

    `threshold_1` and `threshold_2` are the thresholds of the patch that holds
    the pixel. `rule` is "ubestarfm" or "estarfm" (treatment of an abnormal
    similarity). A dictionary given as `details` receives the number of
    similar pixels, the similarities that were replaced, and the p-value and
    slope of the regression where one was calculated.
    """
    valid = (
        np.isfinite(fine_1)
        & np.isfinite(fine_2)
        & np.isfinite(coarse_1)
        & np.isfinite(coarse_2)
        & np.isfinite(target)
    )
    if not valid[row, col]:
        return np.nan, np.nan
    rows, cols = fine_1.shape
    window = (
        slice(max(0, row - radius), min(rows, row + radius + 1)),
        slice(max(0, col - radius), min(cols, col + radius + 1)),
    )
    window_rows, window_cols = np.mgrid[window]
    window_valid = valid[window]

    # Means over the valid pixels of the window: temporal weights.
    mean_target = target[window][window_valid].mean()
    mean_coarse_1 = coarse_1[window][window_valid].mean()
    mean_coarse_2 = coarse_2[window][window_valid].mean()

    similar = (
        window_valid
        & (np.abs(fine_1[window] - fine_1[row, col]) < threshold_1)
        & (np.abs(fine_2[window] - fine_2[row, col]) < threshold_2)
    )
    if similar.sum() > 5:
        f_1 = fine_1[window][similar]
        f_2 = fine_2[window][similar]
        c_1 = coarse_1[window][similar]
        c_2 = coarse_2[window][similar]
        t_0 = target[window][similar]

        bias_1 = c_1.mean() - f_1.mean() if bias_correction else 0.0
        bias_2 = c_2.mean() - f_2.mean() if bias_correction else 0.0

        with np.errstate(divide="ignore", invalid="ignore"):
            similarity = 1.0 - 0.5 * (
                np.abs((f_1 + bias_1 - c_1) / (f_1 + bias_1 + c_1))
                + np.abs((f_2 + bias_2 - c_2) / (f_2 + bias_2 + c_2))
            )
        if rule == "ubestarfm":
            abnormal = ~((similarity >= -1.0) & (similarity <= 1.0))
        else:
            abnormal = np.isnan(similarity)
        if details is not None:
            details["similar"] = int(similar.sum())
            details["replaced"] = int(abnormal.sum())
            details["below_minus_one"] = int(np.sum(similarity < -1.0))
        similarity[abnormal] = 0.5
        distance = 1.0 + np.hypot(window_rows[similar] - row, window_cols[similar] - col) / radius
        weight = 1.0 / ((1.0 - similarity) * distance + 1e-7)
        weight = weight / weight.sum()

        coefficient = 1.0
        if conversion == "regression" and abs(c_1.mean() - c_2.mean()) >= min_change:
            x = np.concatenate([c_1, c_2])
            y = np.concatenate([f_1, f_2])
            if np.ptp(x) > 0 and np.ptp(y) > 0:
                fit = stats.linregress(x, y)
                if details is not None:
                    details["pvalue"] = float(fit.pvalue)
                    details["slope"] = float(fit.slope)
                    details["points"] = int(x.size)
                    details["rvalue"] = float(fit.rvalue)
                if fit.pvalue <= 0.05 and 0 < fit.slope <= 5:
                    coefficient = fit.slope

        temporal_1 = 1.0 / (abs(mean_target - mean_coarse_1) + 1e-10)
        temporal_2 = 1.0 / (abs(mean_target - mean_coarse_2) + 1e-10)
        temporal_1, temporal_2 = (
            temporal_1 / (temporal_1 + temporal_2),
            temporal_2 / (temporal_1 + temporal_2),
        )
        prediction = temporal_1 * (
            fine_1[row, col] + bias_1 + np.sum(weight * coefficient * (t_0 - c_1))
        ) + temporal_2 * (fine_2[row, col] + bias_2 + np.sum(weight * coefficient * (t_0 - c_2)))
        if prediction <= value_range[0] or prediction >= value_range[1]:
            prediction = temporal_1 * np.sum(weight * (f_1 + bias_1)) + temporal_2 * np.sum(
                weight * (f_2 + bias_2)
            )
        return prediction, coefficient

    # Too few similar pixels: the mean change of the window.
    if details is not None:
        details["similar"] = int(similar.sum())
    pixel_1 = fine_1[row, col]
    pixel_2 = fine_2[row, col]
    if bias_correction:
        pixel_1 = pixel_1 - fine_1[window][window_valid].mean() + mean_coarse_1
        pixel_2 = pixel_2 - fine_2[window][window_valid].mean() + mean_coarse_2
    change_1 = mean_target - mean_coarse_1 + 1e-10
    change_2 = mean_target - mean_coarse_2 + 1e-10
    temporal_1 = (1.0 / abs(change_1)) / (1.0 / abs(change_1) + 1.0 / abs(change_2))
    prediction = temporal_1 * (pixel_1 + change_1) + (1.0 - temporal_1) * (pixel_2 + change_2)
    return prediction, 1.0
