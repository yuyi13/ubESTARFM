"""
Script: test_estarfm.py
Objective: Check ESTARFM and ubESTARFM against a NumPy reference and against simple cases.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: Synthetic scenes and the reference implementation in tests/oracles.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_estarfm.py -v
Dependencies: numpy, pytest, scipy and ubestarfm.
"""

from __future__ import annotations

import numpy as np
import pytest

scipy_stats = pytest.importorskip("scipy.stats")

from conftest import make_scene
from oracles import estarfm_oracle

from ubestarfm.api import predict_arrays, train_arrays

RADIUS = 4
PATCH = 13

CASES = {
    # name: (method, options, bias correction, conversion, rule, n_classes)
    "ubestarfm": ("ubestarfm", {}, True, "none", "ubestarfm", 2.0),
    "ubestarfm without correction": (
        "ubestarfm",
        {"bias_correction": False},
        False,
        "none",
        "ubestarfm",
        2.0,
    ),
    "estarfm": ("estarfm", {"min_change": 4.0}, False, "regression", "estarfm", 4.0),
    "estarfm without regression": (
        "estarfm",
        {"conversion": "none"},
        False,
        "none",
        "estarfm",
        4.0,
    ),
}


def reference_image(
    scene, case, value_range, *, radius=RADIUS, patch=PATCH, overrides=None, collect=None
):
    """Predict every pixel with the reference implementation.

    `overrides` replaces options of the case, and a dictionary given as
    `collect` receives the details of every pixel.
    """
    _, options, bias_correction, conversion, rule, n_classes = CASES[case]
    options = {**options, **(overrides or {})}
    n_classes = options.get("n_classes", n_classes)
    threshold_1 = estarfm_oracle.patch_thresholds(scene["fine_1"], patch, n_classes)
    threshold_2 = estarfm_oracle.patch_thresholds(scene["fine_2"], patch, n_classes)
    rows, cols = scene["target"].shape
    prediction = np.full((rows, cols), np.nan)
    coefficient = np.full((rows, cols), np.nan)
    for row in range(rows):
        for col in range(cols):
            details = None if collect is None else {}
            prediction[row, col], coefficient[row, col] = estarfm_oracle.predict_pixel(
                scene["fine_1"],
                scene["fine_2"],
                scene["coarse_1"],
                scene["coarse_2"],
                scene["target"],
                row,
                col,
                radius=radius,
                threshold_1=threshold_1[row, col],
                threshold_2=threshold_2[row, col],
                bias_correction=bias_correction,
                conversion=conversion,
                min_change=options.get("min_change", 0.0),
                rule=rule,
                value_range=value_range,
                details=details,
            )
            if collect is not None:
                collect[(row, col)] = details
    return prediction, coefficient


def kernel_image(
    scene, case, value_range, workers=1, *, radius=RADIUS, patch=PATCH, overrides=None
):
    method, options = CASES[case][:2]
    model = train_arrays(
        scene["fine_1"],
        scene["fine_2"],
        scene["coarse_1"],
        scene["coarse_2"],
        method=method,
        window_radius=radius,
        patch_size=patch,
        workers=workers,
        **{**options, **(overrides or {})},
    )
    return predict_arrays(model, [scene["target"]], value_range, workers=workers)[0]


def assert_kernel_equals_reference(actual, expected) -> None:
    np.testing.assert_array_equal(np.isnan(actual), np.isnan(expected))
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-8, equal_nan=True)


@pytest.mark.parametrize("case", list(CASES))
@pytest.mark.parametrize("seed", [1, 2])
def test_kernel_matches_the_reference_at_every_pixel(case, seed) -> None:
    scene = make_scene(seed)
    value_range = (250.0, 350.0)
    expected, coefficient = reference_image(scene, case, value_range)
    actual = kernel_image(scene, case, value_range, workers=2)

    assert_kernel_equals_reference(actual, expected)
    # Pixels with too few similar pixels and with enough of them both occur.
    assert np.isfinite(expected).sum() > 500
    if case == "estarfm":
        used = coefficient[np.isfinite(coefficient)]
        assert (used != 1.0).sum() > 50, "the regression was never accepted"
        assert (used == 1.0).sum() > 50, "the regression was never rejected"


@pytest.mark.parametrize("case", list(CASES))
def test_out_of_range_predictions_take_the_weighted_fine_mean(case) -> None:
    scene = make_scene(3)
    # A range that every first prediction leaves.
    value_range = (0.0, 1.0)
    expected, _ = reference_image(scene, case, value_range)
    actual = kernel_image(scene, case, value_range)

    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-8, equal_nan=True)


def test_bias_correction_moves_the_fused_image_to_the_coarse_level() -> None:
    scene = make_scene(4, gaps=False)
    value_range = (250.0, 350.0)
    corrected = kernel_image(scene, "ubestarfm", value_range)
    uncorrected = kernel_image(scene, "ubestarfm without correction", value_range)

    # The coarse images sit 2.0 and 3.5 above the fine ones. The corrected
    # fusion follows the coarse target; the uncorrected one keeps the offset.
    assert abs(np.mean(corrected - scene["target"])) < 0.2
    assert np.mean(scene["target"] - uncorrected) > 2.0


def test_target_equal_to_a_training_date_returns_its_fine_image() -> None:
    scene = make_scene(5, gaps=False)
    # Fine and coarse agree on both dates, and the target is the coarse image
    # of the first date: the temporal weight goes to that date and no change
    # is added, so every method returns the first fine image.
    scene["coarse_1"] = scene["fine_1"].copy()
    scene["coarse_2"] = scene["fine_2"].copy()
    scene["target"] = scene["coarse_1"].copy()
    for case in CASES:
        prediction = kernel_image(scene, case, (250.0, 350.0))
        assert np.max(np.abs(prediction - scene["fine_1"])) < 1e-6, case


def test_missing_targets_remove_candidates(small_reference_fixture) -> None:
    model = train_arrays(**small_reference_fixture, window_radius=1, patch_size=5)
    target = small_reference_fixture["coarse_1"] + 0.5
    target[1:4, 1:4] = np.nan
    target[2, 2] = small_reference_fixture["coarse_1"][2, 2] + 0.5
    prediction = predict_arrays(model, [target], (-np.inf, np.inf))[0]

    scene = dict(small_reference_fixture, target=target)
    threshold_1 = estarfm_oracle.patch_thresholds(scene["fine_1"], 5, 2.0)
    threshold_2 = estarfm_oracle.patch_thresholds(scene["fine_2"], 5, 2.0)
    expected, _ = estarfm_oracle.predict_pixel(
        scene["fine_1"],
        scene["fine_2"],
        scene["coarse_1"],
        scene["coarse_2"],
        target,
        2,
        2,
        radius=1,
        threshold_1=threshold_1[2, 2],
        threshold_2=threshold_2[2, 2],
        bias_correction=True,
        conversion="none",
        min_change=0.0,
        rule="ubestarfm",
        value_range=(-np.inf, np.inf),
    )
    assert prediction[2, 2] == pytest.approx(expected, abs=1e-10)
    assert np.isnan(prediction[1, 1])


def test_single_and_batch_predictions_are_identical(scene) -> None:
    model = train_arrays(
        scene["fine_1"],
        scene["fine_2"],
        scene["coarse_1"],
        scene["coarse_2"],
        window_radius=RADIUS,
        patch_size=PATCH,
    )
    second = scene["target"] + 1.0
    batch = predict_arrays(model, [scene["target"], second], (250, 350), workers=3)
    single = predict_arrays(model, [second], (250, 350))

    np.testing.assert_array_equal(batch[1], single[0])


def regression_scene(seed: int) -> dict[str, np.ndarray]:
    """Return a scene whose 4 classes lead the regression to its 4 outcomes.

    Between the 2 dates the fine and the coarse values change by the same
    amount (class 0, accepted), hardly at all (class 1, not significant), by
    12 against 2 (class 2, slope above 5) and in opposite directions
    (class 3, negative slope).
    """
    rng = np.random.default_rng(seed)
    rows, cols, block = 26, 30, 4
    classes = rng.integers(0, 4, size=(rows // block + 1, cols // block + 1))
    classes = classes.repeat(block, axis=0).repeat(block, axis=1)[:rows, :cols]
    base = np.array([290.0, 297.0, 304.0, 311.0])[classes]
    fine_change = np.array([4.5, 0.2, 12.0, 5.0])[classes]
    coarse_change = np.array([4.5, 0.2, 2.0, -5.0])[classes]
    shape = (rows, cols)
    scene = {
        "fine_1": base + rng.normal(0, 0.8, shape),
        "fine_2": base + fine_change + rng.normal(0, 0.8, shape),
        "coarse_1": base + 2.0 + rng.normal(0, 0.3, shape),
        "coarse_2": base + 2.0 + coarse_change + rng.normal(0, 0.3, shape),
    }
    scene["target"] = 0.4 * scene["coarse_1"] + 0.6 * scene["coarse_2"] + rng.normal(0, 0.3, shape)
    return scene


@pytest.mark.parametrize("seed", [11, 12])
def test_regression_is_judged_by_its_significance_and_its_slope(seed) -> None:
    scene = regression_scene(seed)
    value_range = (250.0, 350.0)
    # Without a smallest change, the F test and the bounds of the slope decide.
    overrides = {"min_change": 0.0}
    details = {}
    expected, _ = reference_image(
        scene, "estarfm", value_range, overrides=overrides, collect=details
    )
    actual = kernel_image(scene, "estarfm", value_range, workers=2, overrides=overrides)

    assert_kernel_equals_reference(actual, expected)
    fits = [(d["pvalue"], d["slope"]) for d in details.values() if d and "pvalue" in d]
    accepted = sum(p <= 0.05 and 0 < slope <= 5 for p, slope in fits)
    not_significant = sum(p > 0.05 for p, slope in fits)
    negative = sum(p <= 0.05 and slope <= 0 for p, slope in fits)
    too_steep = sum(p <= 0.05 and slope > 5 for p, slope in fits)
    assert min(accepted, not_significant, negative, too_steep) > 20, (
        accepted,
        not_significant,
        negative,
        too_steep,
    )


@pytest.mark.parametrize("seed", [21, 22])
def test_degrees_of_freedom_of_the_f_test_are_two_n_minus_two(seed) -> None:
    scene = regression_scene(seed)
    value_range = (250.0, 350.0)
    overrides = {"min_change": 0.0}
    details = {}
    # A window of 3 x 3 pixels gives 6 to 9 similar pixels, so that one degree
    # of freedom more or less moves a p-value across 0.05.
    expected, _ = reference_image(
        scene, "estarfm", value_range, radius=1, overrides=overrides, collect=details
    )
    actual = kernel_image(scene, "estarfm", value_range, radius=1, overrides=overrides)

    assert_kernel_equals_reference(actual, expected)
    decided_by_one_degree = 0
    for values in details.values():
        if values and "pvalue" in values and abs(values["rvalue"]) < 1.0:
            points = values["points"]
            ratio = values["rvalue"] ** 2 / (1.0 - values["rvalue"] ** 2)
            # The p-value that 2 n - 1 degrees of freedom would give.
            other = scipy_stats.f.sf(ratio * (points - 1), 1, points - 1)
            decided_by_one_degree += (values["pvalue"] > 0.05) != (other > 0.05)
    # Both scenes hold 4 such pixels; the kernel has to agree at each of them.
    assert decided_by_one_degree >= 3


def test_default_smallest_change_is_two_percent_of_the_upper_bound() -> None:
    scene = make_scene(13)
    value_range = (250.0, 350.0)
    by_default = kernel_image(scene, "estarfm", value_range, overrides={"min_change": None})
    explicit = kernel_image(scene, "estarfm", value_range, overrides={"min_change": 7.0})
    without = kernel_image(scene, "estarfm", value_range, overrides={"min_change": 0.0})

    np.testing.assert_array_equal(by_default, explicit)
    assert np.nanmax(np.abs(by_default - without)) > 0.01


@pytest.mark.parametrize("case", list(CASES))
def test_abnormal_similarities_follow_the_rule_of_the_method(case) -> None:
    # Values around 0, as anomalies have them: the ratio (F - C) / (F + C)
    # then leaves [-1, 1], and it is not a number where F and C are both 0.
    scene = {name: values - 304.5 for name, values in make_scene(14, gaps=False).items()}
    rng = np.random.default_rng(14)
    zeros = rng.choice(scene["target"].size, size=60, replace=False)
    for name in ("fine_1", "coarse_1"):
        scene[name].flat[zeros[:30]] = 0.0
    for name in ("fine_2", "coarse_2"):
        scene[name].flat[zeros[30:]] = 0.0
    value_range = (-60.0, 60.0)
    details = {}
    expected, _ = reference_image(scene, case, value_range, collect=details)
    actual = kernel_image(scene, case, value_range, workers=2)

    assert_kernel_equals_reference(actual, expected)
    replaced = sum(d.get("replaced", 0) for d in details.values())
    below = sum(d.get("below_minus_one", 0) for d in details.values())
    assert below > 100, "no similarity below -1 in this scene"
    if CASES[case][4] == "ubestarfm":
        # ubESTARFM replaces a similarity outside [-1, 1] or not a number.
        assert replaced >= below
        if case == "ubestarfm without correction":
            assert replaced > below, "no similarity was not a number"
    else:
        # ESTARFM replaces only what is not a number and keeps a value below -1.
        assert 0 < replaced < below


def test_constant_patch_has_no_similar_pixels() -> None:
    scene = make_scene(15, gaps=False)
    # The first patch of the first fine image holds one value. Its standard
    # deviation, and with it the threshold, is exactly 0, as in R.
    scene["fine_1"][:PATCH, :PATCH] = 300.1
    value_range = (250.0, 350.0)
    for case in CASES:
        details = {}
        expected, _ = reference_image(scene, case, value_range, collect=details)
        actual = kernel_image(scene, case, value_range)

        assert_kernel_equals_reference(actual, expected)
        inside = [details[(row, col)]["similar"] for row in range(PATCH) for col in range(PATCH)]
        assert max(inside) == 0, case


def tie_scene(dates: str = "both") -> dict[str, np.ndarray]:
    """Return 3 x 3 images in whole numbers with exact thresholds.

    The fine values 2, -2 and 7 times 0 have a standard deviation of exactly
    1. With one class the threshold is 2, which is the difference between the
    central pixel and the 2 outer values. `dates="both"` puts this tie on
    both dates. `dates="second"` puts it on the second date only: on the
    first date the outer values differ by 3 from the centre, below the
    threshold of 3.16 of that date.
    """
    fine_2 = np.array([[2.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, -2.0]]) + 10.0
    if dates == "both":
        fine_1 = fine_2 - 10.0
    else:
        fine_1 = np.array([[3.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, -1.0, -3.0]])
    coarse_1 = np.array([[50.0, -1.0, 1.0], [-1.0, 0.0, 1.0], [0.0, 0.0, -50.0]])
    return {
        "fine_1": fine_1,
        "fine_2": fine_2,
        "coarse_1": coarse_1,
        "coarse_2": coarse_1 + 4.0,
        "target": coarse_1 + np.array([[30.0, 1.0, 2.0], [3.0, 1.0, 2.0], [1.0, 3.0, -30.0]]),
    }


@pytest.mark.parametrize("dates", ["both", "second"])
@pytest.mark.parametrize("case", list(CASES))
def test_a_difference_equal_to_the_threshold_is_not_similar(case, dates) -> None:
    scene = tie_scene(dates)
    value_range = (-1000.0, 1000.0)
    overrides = {"n_classes": 1.0}
    if case == "estarfm":
        # The mean coarse values of the 7 similar pixels are 0 and 4, so that
        # their change equals the smallest change, which still counts.
        overrides["min_change"] = 4.0
    details = {}
    expected, coefficient = reference_image(
        scene, case, value_range, radius=1, patch=3, overrides=overrides, collect=details
    )
    actual = kernel_image(scene, case, value_range, radius=1, patch=3, overrides=overrides)

    assert_kernel_equals_reference(actual, expected)
    assert details[(1, 1)]["similar"] == 7
    if case == "estarfm":
        assert coefficient[1, 1] != 1.0, "the regression was not used"
        if dates == "both":
            assert coefficient[1, 1] == pytest.approx(2.1875)

    # With a threshold just above 2 the 2 outer pixels join, and the central
    # prediction changes: the test separates < from <=.
    wider = {**overrides, "n_classes": 1.0 / (1.0 + 1e-9)}
    joined, _ = reference_image(scene, case, value_range, radius=1, patch=3, overrides=wider)
    assert abs(joined[1, 1] - expected[1, 1]) > 0.01


@pytest.mark.parametrize("similar", [5, 6, 7])
@pytest.mark.parametrize("case", list(CASES))
def test_more_than_five_similar_pixels_are_needed(case, similar) -> None:
    rng = np.random.default_rng(16)
    # The central pixel and `similar` - 1 others hold 0, the rest 100.
    fine_1 = np.full(9, 100.0)
    fine_1[[4, 0, 2, 6, 8, 1, 3][:similar]] = 0.0
    fine_1 = fine_1.reshape(3, 3)
    scene = {
        "fine_1": fine_1,
        "fine_2": fine_1 + 3.0,
        "coarse_1": fine_1 + 2.0 + rng.normal(0, 1, (3, 3)),
        "coarse_2": fine_1 + 6.0 + rng.normal(0, 1, (3, 3)),
    }
    scene["target"] = 0.5 * (scene["coarse_1"] + scene["coarse_2"]) + rng.normal(0, 1, (3, 3))
    value_range = (-1000.0, 1000.0)
    overrides = {"n_classes": 2.0}
    if case == "estarfm":
        overrides["min_change"] = 0.0
    details = {}
    expected, _ = reference_image(
        scene, case, value_range, radius=1, patch=3, overrides=overrides, collect=details
    )
    actual = kernel_image(scene, case, value_range, radius=1, patch=3, overrides=overrides)

    assert_kernel_equals_reference(actual, expected)
    assert details[(1, 1)]["similar"] == similar


@pytest.mark.parametrize("case", list(CASES))
def test_a_prediction_equal_to_a_bound_is_replaced(case) -> None:
    scene = make_scene(23, gaps=False)
    overrides = {"min_change": 4.0} if case == "estarfm" else None
    free = kernel_image(scene, case, (250.0, 350.0), overrides=overrides)
    # Every first prediction lies beyond this range and is replaced.
    replaced = kernel_image(scene, case, (0.0, 1.0), overrides=overrides)
    row, col = 12, 14
    assert abs(replaced[row, col] - free[row, col]) > 1e-6

    # The range leaves the model as it is, so the first prediction of this
    # pixel is the same number again, and it now lies exactly on a bound.
    upper = kernel_image(scene, case, (250.0, free[row, col]), overrides=overrides)
    lower = kernel_image(scene, case, (free[row, col], 350.0), overrides=overrides)

    assert upper[row, col] == replaced[row, col]
    assert lower[row, col] == replaced[row, col]
