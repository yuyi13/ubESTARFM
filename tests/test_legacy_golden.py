"""
Script: test_legacy_golden.py
Objective: Check that ubESTARFM reproduces the fused image of the 2023 release.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: The example images and tests/fixtures/legacy/fused_result.tif.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_legacy_golden.py -v
Dependencies: numpy, pytest, rasterio and ubestarfm.
"""

from __future__ import annotations

import numpy as np
import rasterio

from ubestarfm import predict, train


def test_ubestarfm_matches_the_published_fused_image(example, root) -> None:
    model = train(
        example["fine_1"],
        example["fine_2"],
        example["coarse_1"],
        example["coarse_2"],
        workers=4,
    )
    prediction = predict(model, example["coarse_target"], value_range=(250, 350), workers=4)
    with rasterio.open(root / "tests" / "fixtures" / "legacy" / "fused_result.tif") as dataset:
        legacy = dataset.read(1, masked=True).filled(np.nan).astype(np.float64)
        assert dataset.transform.almost_equals(prediction.profile["transform"], precision=1e-12)

    # The 2023 defaults: window of 51 pixels, patches of 200 pixels.
    assert (model.window_radius, model.patch_size) == (25, 200)
    np.testing.assert_array_equal(np.isnan(prediction.values), np.isnan(legacy))
    # The published image is stored in single precision.
    # Half a step of the 32-bit values of the published file is 1.53e-5 K near 300 K.
    np.testing.assert_allclose(prediction.values, legacy, rtol=0, atol=2e-5, equal_nan=True)
