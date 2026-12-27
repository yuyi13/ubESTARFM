"""
Script: test_starfm.py
Objective: Check STARFM against a NumPy reference and against the result of ImageFusion.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: Synthetic scenes, tests/oracles and the rasters in tests/fixtures/imagefusion.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_starfm.py -v
Dependencies: numpy, pytest, rasterio and ubestarfm.
"""

from __future__ import annotations

import numpy as np
import pytest
import rasterio
from conftest import make_scene
from oracles import starfm_oracle

from ubestarfm.api import predict_arrays, train_arrays

RADIUS = 4
VALUE_RANGE = (250.0, 350.0)
SCALE = 10000.0 / (VALUE_RANGE[1] - VALUE_RANGE[0])
UNCERTAINTY = 0.005 * (VALUE_RANGE[1] - VALUE_RANGE[0])


def reference_image(
    scene,
    pairs,
    strict,
    temporal_weight,
    *,
    radius=RADIUS,
    n_classes=40.0,
    fine_uncertainty=UNCERTAINTY,
    coarse_uncertainty=UNCERTAINTY,
    scale=SCALE,
):
    fine = [scene[f"fine_{pair}"] for pair in range(1, pairs + 1)]
    coarse = [scene[f"coarse_{pair}"] for pair in range(1, pairs + 1)]
    tolerance = starfm_oracle.tolerances(fine, n_classes)
    rows, cols = scene["target"].shape
    prediction = np.full((rows, cols), np.nan)
    for row in range(rows):
        for col in range(cols):
            prediction[row, col] = starfm_oracle.predict_pixel(
                fine,
                coarse,
                scene["target"],
                row,
                col,
                radius=radius,
                tolerance=tolerance,
                strict=strict,
                temporal_weight=temporal_weight,
                fine_uncertainty=fine_uncertainty,
                coarse_uncertainty=coarse_uncertainty,
                scale=scale,
            )
    return prediction


def kernel_image(scene, pairs, workers=1, *, radius=RADIUS, value_range=VALUE_RANGE, **options):
    if pairs == 2:
        images = {name: scene[name] for name in ("fine_1", "fine_2", "coarse_1", "coarse_2")}
    else:
        images = {"fine_1": scene["fine_1"], "coarse_1": scene["coarse_1"]}
    model = train_arrays(
        **images, method="starfm", window_radius=radius, workers=workers, **options
    )
    return predict_arrays(model, [scene["target"]], value_range, workers=workers)[0]


@pytest.mark.parametrize("pairs", [1, 2])
@pytest.mark.parametrize("strict", [False, True])
@pytest.mark.parametrize("temporal_weight", [False, True])
def test_kernel_matches_the_reference_at_every_pixel(pairs, strict, temporal_weight) -> None:
    scene = make_scene(7)
    expected = reference_image(scene, pairs, strict, temporal_weight)
    actual = kernel_image(scene, pairs, workers=2, strict=strict, temporal_weight=temporal_weight)

    np.testing.assert_array_equal(np.isnan(actual), np.isnan(expected))
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-8, equal_nan=True)
    assert np.isfinite(expected).sum() > 500


@pytest.mark.parametrize("pairs", [1, 2])
@pytest.mark.parametrize("strict", [False, True])
@pytest.mark.parametrize(("fine_uncertainty", "coarse_uncertainty"), [(0.2, 1.5), (2.0, 0.0)])
def test_unequal_uncertainties_enter_their_own_terms(
    pairs, strict, fine_uncertainty, coarse_uncertainty
) -> None:
    scene = make_scene(17)
    settings = {"fine_uncertainty": fine_uncertainty, "coarse_uncertainty": coarse_uncertainty}
    expected = reference_image(scene, pairs, strict, True, **settings)
    actual = kernel_image(scene, pairs, workers=2, strict=strict, temporal_weight=True, **settings)

    np.testing.assert_array_equal(np.isnan(actual), np.isnan(expected))
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-8, equal_nan=True)
    # Swapping the 2 uncertainties changes the result, so each has its own
    # place. One pair with the lenient filter is the exception in this scene.
    if pairs == 2 or strict:
        swapped = reference_image(
            scene,
            pairs,
            strict,
            True,
            fine_uncertainty=coarse_uncertainty,
            coarse_uncertainty=fine_uncertainty,
        )
        assert np.nanmax(np.abs(swapped - expected)) > 0.1


def test_a_difference_equal_to_the_tolerance_is_not_similar() -> None:
    # The fine values 2, -2 and 6 times 0 have a standard deviation (divided
    # by n) of exactly 1. With one class the tolerance is 2, which is the
    # difference between a pixel of 0 and the 2 outer values.
    fine = np.array([[2.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, -2.0]])
    coarse = np.array([[40.0, 1.0, -1.0, 2.0], [0.0, 1.0, -2.0, -40.0]])
    scene = {
        "fine_1": fine,
        "coarse_1": coarse,
        "target": coarse + np.array([[25.0, 1.0, 2.0, 3.0], [2.0, 1.0, 3.0, -25.0]]),
    }
    settings = {
        "n_classes": 1.0,
        "fine_uncertainty": 0.0,
        "coarse_uncertainty": 0.0,
    }
    value_range = (0.0, 10000.0)
    expected = reference_image(scene, 1, False, False, radius=2, scale=1.0, **settings)
    actual = kernel_image(scene, 1, radius=2, value_range=value_range, **settings)

    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)
    # With a tolerance just above 2 the outer pixels join the pixels of 0.
    joined = reference_image(
        scene, 1, False, False, radius=2, scale=1.0, **{**settings, "n_classes": 1.0 / (1.0 + 1e-9)}
    )
    assert np.max(np.abs(joined - expected)) > 0.01


def test_a_product_equal_to_the_combined_uncertainty_keeps_its_weight() -> None:
    # 6 pixels of 0 are similar to each other. Their fine and coarse values
    # agree, so that (1 + S)(1 + T) is 1 where the coarse value did not change
    # and 4 where it rose by 3. With an uncertainty of 1 for the fine values
    # the combined uncertainty is exactly 1, and a product of 1 keeps the
    # weight 1 / D.
    scene = {
        "fine_1": np.array([[0.0, 0.0, 0.0, 4.0], [0.0, 0.0, 0.0, -4.0]]),
        "coarse_1": np.array([[0.0, 0.0, 0.0, 9.0], [0.0, 0.0, 0.0, -9.0]]),
        "target": np.array([[0.0, 3.0, 0.0, 9.0], [3.0, 0.0, 3.0, -9.0]]),
    }
    settings = {"n_classes": 1.0, "fine_uncertainty": 1.0, "coarse_uncertainty": 0.0}
    expected = reference_image(scene, 1, False, True, radius=2, scale=1.0, **settings)
    actual = kernel_image(
        scene, 1, radius=2, value_range=(0.0, 10000.0), temporal_weight=True, **settings
    )

    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)
    # An uncertainty just above 1 puts these products below it, and their
    # weight becomes 1.
    above = reference_image(
        scene, 1, False, True, radius=2, scale=1.0, **{**settings, "fine_uncertainty": 1.0 + 1e-9}
    )
    assert np.max(np.abs(above - expected)) > 0.01


def test_default_uses_the_temporal_weight_with_two_pairs_only() -> None:
    scene = make_scene(8)
    two = kernel_image(scene, 2)
    np.testing.assert_allclose(
        two, reference_image(scene, 2, False, True), rtol=0, atol=1e-8, equal_nan=True
    )
    one = kernel_image(scene, 1)
    np.testing.assert_allclose(
        one, reference_image(scene, 1, False, False), rtol=0, atol=1e-8, equal_nan=True
    )


def test_result_does_not_depend_on_the_unit() -> None:
    scene = make_scene(9, gaps=False)
    kelvin = kernel_image(scene, 2)
    # The same scene in units of 0.01 K, with the range in the same unit.
    scaled = {name: values * 100.0 for name, values in scene.items()}
    model = train_arrays(
        scaled["fine_1"],
        scaled["fine_2"],
        scaled["coarse_1"],
        scaled["coarse_2"],
        method="starfm",
        window_radius=RADIUS,
    )
    centikelvin = predict_arrays(model, [scaled["target"]], (25000.0, 35000.0))[0]

    np.testing.assert_allclose(centikelvin / 100.0, kelvin, rtol=0, atol=1e-8)


def test_no_change_returns_the_fine_image() -> None:
    scene = make_scene(10, gaps=False)
    scene["target"] = scene["coarse_1"].copy()
    prediction = kernel_image(scene, 1, strict=True)

    # Every candidate carries its own fine value; the weighted mean stays
    # within the spread of the similar pixels.
    assert np.max(np.abs(prediction - scene["fine_1"])) < 1.0


def read_bands(path):
    with rasterio.open(path) as dataset:
        values = dataset.read().astype(np.float64)
        values[values == dataset.nodata] = np.nan
        return values


def test_one_pair_reproduces_imagefusion(root) -> None:
    folder = root / "tests" / "fixtures" / "imagefusion"
    fine = read_bands(folder / "landsat_filled_2020068.tif")
    coarse = read_bands(folder / "modis_filled_2020068.tif")
    target = read_bands(folder / "modis_filled_2020073.tif")
    reference = read_bands(folder / "reference_starfm_2020073.tif")

    # ImageFusion ran with a window of 51 pixels, 40 classes and
    # uncertainties of 50, which a range of 0 to 10000 gives here.
    for band in range(fine.shape[0]):
        model = train_arrays(
            fine_1=fine[band], coarse_1=coarse[band], method="starfm", window_radius=25
        )
        prediction = predict_arrays(model, [target[band]], (0.0, 10000.0))[0]
        # The reference is stored and was calculated in single precision.
        np.testing.assert_allclose(prediction, reference[band], rtol=0, atol=1e-3)
