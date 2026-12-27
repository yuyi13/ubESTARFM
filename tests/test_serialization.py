"""
Script: test_serialization.py
Objective: Check that a saved model predicts as the model it was saved from.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: Synthetic scenes and temporary model files.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_serialization.py -v
Dependencies: numpy, pytest and ubestarfm.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

import ubestarfm
from ubestarfm import load_model, save_model
from ubestarfm.api import predict_arrays, train_arrays


@pytest.mark.parametrize("method", ubestarfm.METHODS)
def test_model_round_trip(scene, method, tmp_path) -> None:
    model = train_arrays(
        scene["fine_1"],
        scene["fine_2"],
        scene["coarse_1"],
        scene["coarse_2"],
        method=method,
        window_radius=3,
        n_classes=3,
    )
    path = tmp_path / "model.npz"
    save_model(model, path)
    loaded = load_model(path)

    assert loaded.method == method
    assert loaded.options == model.options
    np.testing.assert_array_equal(loaded.candidate_masks, model.candidate_masks)
    np.testing.assert_array_equal(loaded.reference_values, model.reference_values)
    assert loaded.profile["transform"] == model.profile["transform"]
    assert loaded.profile["crs"] == model.profile["crs"]
    np.testing.assert_array_equal(
        predict_arrays(loaded, [scene["target"]], (250, 350))[0],
        predict_arrays(model, [scene["target"]], (250, 350))[0],
    )


def test_load_rejects_unsupported_schema(small_reference_fixture, tmp_path) -> None:
    model = train_arrays(**small_reference_fixture, window_radius=1, patch_size=5)
    path = tmp_path / "model.npz"
    save_model(model, path)
    with np.load(path, allow_pickle=False) as stored:
        arrays = {name: stored[name] for name in stored.files if name != "metadata_json"}
        metadata = json.loads(str(stored["metadata_json"]))
    metadata["schema_version"] = 1
    np.savez_compressed(path, **arrays, metadata_json=np.array(json.dumps(metadata)))

    with pytest.raises(ValueError, match="train the model again"):
        load_model(path)
