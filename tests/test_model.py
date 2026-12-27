"""
Script: test_model.py
Objective: Check that a model validates its parts and cannot be changed.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: Small arrays and a raster profile.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_model.py -v
Dependencies: numpy, pytest, rasterio and ubestarfm.
"""

from __future__ import annotations

from dataclasses import FrozenInstanceError, replace

import numpy as np
import pytest
from rasterio.crs import CRS
from rasterio.transform import from_origin

from ubestarfm import FusionModel
from ubestarfm.model import SCHEMA_VERSION


def valid_model() -> FusionModel:
    return FusionModel(
        schema_version=SCHEMA_VERSION,
        package_version="3.0.0.dev0",
        method="ubestarfm",
        options={},
        reference_values=np.zeros((4, 2, 2), dtype=np.float64),
        reference_valid=np.ones((2, 2), dtype=np.bool_),
        candidate_masks=np.zeros((4, 2), dtype=np.uint8),
        patch_thresholds=np.ones((1, 2), dtype=np.float64),
        profile={
            "height": 2,
            "width": 2,
            "transform": from_origin(0, 2, 1, 1),
            "crs": CRS.from_epsg(4326),
            "nodata": np.nan,
            "dtype": "float32",
            "count": 1,
            "driver": "GTiff",
        },
        window_radius=1,
        patch_size=2,
    )


def test_model_fills_in_the_default_options() -> None:
    model = valid_model()

    assert model.options == {"n_classes": 2.0, "bias_correction": True}
    assert model.pairs == 2
    assert model.shape == (2, 2)


def test_model_rejects_unsupported_schema() -> None:
    with pytest.raises(ValueError, match="Unsupported model version"):
        replace(valid_model(), schema_version=1)


def test_model_rejects_parts_that_do_not_fit() -> None:
    with pytest.raises(ValueError, match="method must be one of"):
        replace(valid_model(), method="zero_bias")
    with pytest.raises(ValueError, match="candidate_masks"):
        replace(valid_model(), candidate_masks=np.zeros((3, 2), dtype=np.uint8))
    with pytest.raises(ValueError, match="patch_thresholds"):
        replace(valid_model(), patch_size=1)
    with pytest.raises(ValueError, match="two pairs"):
        replace(valid_model(), reference_values=np.zeros((2, 2, 2)))


def test_model_is_frozen() -> None:
    model = valid_model()
    with pytest.raises(FrozenInstanceError):
        model.method = "starfm"
    with pytest.raises(ValueError):
        model.reference_values[0, 0, 0] = 1.0
