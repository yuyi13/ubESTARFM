"""
Script: test_kernel.py
Objective: Check parts of the C++ kernel at their limits: the F distribution, thresholds and sizes.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: Small arrays built in the tests.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_kernel.py -v
Dependencies: numpy, pytest, scipy and the compiled kernel ubestarfm._core.
"""

from __future__ import annotations

import numpy as np
import pytest
from conftest import make_scene

from ubestarfm import _core
from ubestarfm.api import predict_arrays, train_arrays

scipy_stats = pytest.importorskip("scipy.stats")


def test_f_distribution_agrees_with_scipy() -> None:
    # The significance of the ESTARFM regression: F with 1 and 2 n - 2 degrees
    # of freedom, for 6 to 2,601 similar pixels of a window of 51 x 51 pixels.
    worst = 0.0
    for dof in (1, 2, 5, 10, 30, 100, 400, 1500, 5200):
        for f in np.logspace(-6, 4, 81):
            expected = scipy_stats.f.sf(f, 1, dof)
            actual = _core.f_upper_tail(float(f), 1.0, float(dof))
            if expected > 1e-300:
                worst = max(worst, abs(actual - expected) / expected)
    assert worst < 1e-9

    # Around the threshold of 0.05 the two agree far better than a decision needs.
    for dof in (10, 100, 5200):
        f = scipy_stats.f.isf(0.05, 1, dof)
        assert _core.f_upper_tail(float(f), 1.0, float(dof)) == pytest.approx(0.05, rel=1e-9)

    assert _core.f_upper_tail(0.0, 1.0, 10.0) == 1.0
    assert _core.f_upper_tail(np.inf, 1.0, 10.0) == 0.0
    assert np.isnan(_core.f_upper_tail(np.nan, 1.0, 10.0))


@pytest.mark.parametrize("method", ["ubestarfm", "starfm"])
def test_a_patch_needs_two_values_for_a_threshold(method) -> None:
    scene = make_scene(18, rows=8, cols=12, gaps=False)
    # Patches of 4 x 4 pixels: the first keeps 1 value of the first fine
    # image, the second keeps 2, the third stays complete.
    scene["fine_1"][:4, :4] = np.nan
    scene["fine_1"][0, 0] = 300.0
    scene["fine_1"][:4, 4:8] = np.nan
    scene["fine_1"][0, 4] = 300.0
    scene["fine_1"][3, 7] = 302.0
    model = train_arrays(
        scene["fine_1"],
        scene["fine_2"],
        scene["coarse_1"],
        scene["coarse_2"],
        method=method,
        window_radius=2,
        patch_size=4,
        n_classes=2.0,
    )
    thresholds = model.patch_thresholds[:, 0]

    assert np.isnan(thresholds[0])
    # 300 and 302: standard deviation of 1.414 (n - 1, ubESTARFM) or 1 (n, STARFM).
    expected = np.sqrt(2.0) if method == "ubestarfm" else 1.0
    assert thresholds[1] == pytest.approx(expected, abs=1e-12)
    assert np.isfinite(thresholds[2])
    # Without a threshold no pixel is similar, and the lone pixel is still predicted.
    prediction = predict_arrays(model, [scene["target"]], (250.0, 350.0))[0]
    assert np.isfinite(prediction[0, 0])


@pytest.mark.parametrize("method", ["ubestarfm", "estarfm", "starfm"])
def test_a_patch_larger_than_the_image_is_the_whole_image(method) -> None:
    scene = make_scene(19, rows=9, cols=9)
    images = (scene["fine_1"], scene["fine_2"], scene["coarse_1"], scene["coarse_2"])
    whole = train_arrays(*images, method=method, window_radius=2, patch_size=9)
    # The largest whole number of the kernel; a sum with it would overflow.
    largest = train_arrays(*images, method=method, window_radius=2, patch_size=2**31 - 1)

    np.testing.assert_array_equal(largest.patch_thresholds, whole.patch_thresholds)
    np.testing.assert_array_equal(
        predict_arrays(largest, [scene["target"]], (250.0, 350.0))[0],
        predict_arrays(whole, [scene["target"]], (250.0, 350.0))[0],
    )


def test_a_window_beyond_the_largest_one_is_refused() -> None:
    scene = make_scene(20, rows=4, cols=4, gaps=False)
    images = (scene["fine_1"], scene["fine_2"], scene["coarse_1"], scene["coarse_2"])
    with pytest.raises(ValueError, match="window_radius must lie between 1 and 23169"):
        train_arrays(*images, window_radius=23170, patch_size=4)


def test_more_workers_than_rows_give_the_same_result() -> None:
    scene = make_scene(21, rows=5, cols=40)
    images = (scene["fine_1"], scene["fine_2"], scene["coarse_1"], scene["coarse_2"])
    one = predict_arrays(
        train_arrays(*images, window_radius=3, patch_size=20), [scene["target"]], (250.0, 350.0)
    )[0]
    many = predict_arrays(
        train_arrays(*images, window_radius=3, patch_size=20, workers=64),
        [scene["target"]],
        (250.0, 350.0),
        workers=64,
    )[0]

    np.testing.assert_array_equal(many, one)
