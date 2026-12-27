"""
Script: test_api.py
Objective: Check the public Python interface: methods, options, rasters in and out.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: The example images of the package and temporary output paths.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_api.py -v
Dependencies: numpy, pytest, rasterio and ubestarfm.
"""

from __future__ import annotations

import numpy as np
import pytest
import rasterio

import ubestarfm
from ubestarfm import fit_predict_batch, predict, predict_batch, train

LST = (250, 350)


def train_example(example, **arguments):
    return train(
        example["fine_1"],
        example["fine_2"],
        example["coarse_1"],
        example["coarse_2"],
        **arguments,
    )


def test_example_data_are_installed_with_the_package(example) -> None:
    assert sorted(example) == ["coarse_1", "coarse_2", "coarse_target", "fine_1", "fine_2"]
    for path in example.values():
        with rasterio.open(path) as dataset:
            assert dataset.shape == (400, 400)


def test_prediction_keeps_the_grid_of_the_training_images(example, tmp_path) -> None:
    model = train_example(example, window_radius=2, patch_size=100)
    output = tmp_path / "prediction.tif"
    single = predict(model, example["coarse_target"], value_range=LST, output_path=output)
    batch = predict_batch(
        model, [example["coarse_target"], example["coarse_target"]], value_range=LST
    )

    assert output.exists()
    np.testing.assert_array_equal(batch[0].values, batch[1].values)
    with rasterio.open(output) as dataset:
        assert dataset.shape == single.values.shape
        assert dataset.transform == single.profile["transform"]
        assert dataset.crs == single.profile["crs"]
        written = dataset.read(1, masked=True).filled(np.nan)
    np.testing.assert_allclose(written, single.values, rtol=0, atol=1e-4, equal_nan=True)


def test_prediction_refuses_unrequested_overwrite(example, tmp_path) -> None:
    model = train_example(example, window_radius=1, patch_size=100)
    output = tmp_path / "prediction.tif"
    output.touch()

    with pytest.raises(FileExistsError):
        predict(model, example["coarse_target"], value_range=LST, output_path=output)


def test_value_range_has_no_default(example) -> None:
    model = train_example(example, window_radius=1, patch_size=100)

    with pytest.raises(TypeError, match="value_range"):
        predict(model, example["coarse_target"])
    with pytest.raises(ValueError, match="increasing"):
        predict(model, example["coarse_target"], value_range=(350, 250))


@pytest.mark.parametrize("method", ubestarfm.METHODS)
def test_every_method_predicts_the_example(example, method) -> None:
    model = train_example(example, method=method, window_radius=3)
    prediction = predict(model, example["coarse_target"], value_range=LST, workers=2)

    assert model.method == method
    assert model.patch_size == (ubestarfm.DEFAULT_PATCH_SIZE[method] or 400)
    assert np.isfinite(prediction.values).sum() == 159999
    assert 280 < np.nanmean(prediction.values) < 340


def test_starfm_accepts_one_pair_and_the_others_do_not(example) -> None:
    model = train(
        fine_1=example["fine_1"], coarse_1=example["coarse_1"], method="starfm", window_radius=3
    )
    assert model.pairs == 1
    assert model.candidate_masks.shape[0] == 0
    assert np.isfinite(predict(model, example["coarse_target"], value_range=LST).values).any()

    with pytest.raises(ValueError, match="two pairs"):
        train(fine_1=example["fine_1"], coarse_1=example["coarse_1"], method="estarfm")
    with pytest.raises(ValueError, match="together"):
        train(example["fine_1"], example["fine_2"], example["coarse_1"])


def test_options_are_checked(example) -> None:
    with pytest.raises(ValueError, match="method must be one of"):
        train_example(example, method="fsdaf")
    with pytest.raises(ValueError, match="Unknown option for ubestarfm: conversion"):
        train_example(example, conversion="none")
    with pytest.raises(ValueError, match="conversion must be"):
        train_example(example, method="estarfm", conversion="fixed")
    with pytest.raises(ValueError, match="n_classes"):
        train_example(example, n_classes=0)

    model = train_example(example, method="starfm", window_radius=2, strict=True, n_classes=20)
    assert model.options["strict"] is True
    assert model.options["n_classes"] == 20.0
    with pytest.raises(ValueError, match="finite value_range"):
        predict(model, example["coarse_target"], value_range=(-np.inf, np.inf))


def test_fit_predict_batch_trains_and_predicts(example, tmp_path) -> None:
    outputs = [tmp_path / "a.tif", tmp_path / "b.tif"]
    predictions = fit_predict_batch(
        example["fine_1"],
        example["fine_2"],
        example["coarse_1"],
        example["coarse_2"],
        [example["coarse_target"], example["coarse_target"]],
        value_range=LST,
        output_paths=outputs,
        method="ubestarfm",
        window_radius=2,
        patch_size=100,
    )

    assert len(predictions) == 2
    assert all(path.exists() for path in outputs)
