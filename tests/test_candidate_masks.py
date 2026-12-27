"""
Script: test_candidate_masks.py
Objective: Check the packed similar pixels that training stores.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: A small reference fixture and the example images.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_candidate_masks.py -v
Dependencies: numpy, pytest and ubestarfm.
"""

from __future__ import annotations

import numpy as np
import pytest

from ubestarfm import train
from ubestarfm.api import train_arrays, unpack_candidates


def test_candidate_bits_use_column_major_window_order(small_reference_fixture) -> None:
    model = train_arrays(**small_reference_fixture, window_radius=1, patch_size=5)
    rows, cols = unpack_candidates(model, row=2, col=2)

    np.testing.assert_array_equal(rows, np.array([2, 3, 1, 2, 3, 1, 2, 3]))
    np.testing.assert_array_equal(cols, np.array([1, 1, 2, 2, 2, 3, 3, 3]))


def test_masks_follow_the_number_of_classes(small_reference_fixture) -> None:
    corrected = train_arrays(**small_reference_fixture, window_radius=1, patch_size=5)
    uncorrected = train_arrays(
        **small_reference_fixture, window_radius=1, patch_size=5, bias_correction=False
    )
    estarfm = train_arrays(
        **small_reference_fixture, window_radius=1, patch_size=5, method="estarfm", n_classes=2
    )
    narrow = train_arrays(
        **small_reference_fixture, window_radius=1, patch_size=5, method="estarfm"
    )

    np.testing.assert_array_equal(corrected.candidate_masks, uncorrected.candidate_masks)
    np.testing.assert_array_equal(corrected.candidate_masks, estarfm.candidate_masks)
    # Four classes halve the threshold, so fewer pixels are similar.
    np.testing.assert_allclose(narrow.patch_thresholds * 2, corrected.patch_thresholds)
    assert (
        np.unpackbits(narrow.candidate_masks).sum() < np.unpackbits(corrected.candidate_masks).sum()
    )


def test_thresholds_are_the_sample_standard_deviation_of_every_patch(scene) -> None:
    model = train_arrays(
        scene["fine_1"],
        scene["fine_2"],
        scene["coarse_1"],
        scene["coarse_2"],
        window_radius=2,
        patch_size=13,
    )
    first = scene["fine_1"][:13, :13]
    last = scene["fine_2"][13:, 26:]

    assert model.patch_thresholds.shape == (6, 2)
    assert model.patch_thresholds[0, 0] == pytest.approx(np.nanstd(first, ddof=1), rel=1e-12)
    assert model.patch_thresholds[5, 1] == pytest.approx(np.nanstd(last, ddof=1), rel=1e-12)
    assert model.patch_ids[0, 0] == 1 and model.patch_ids[-1, -1] == 6


def test_training_does_not_depend_on_the_number_of_threads(scene) -> None:
    arguments = {"window_radius": 3, "patch_size": 7}
    images = [scene[name] for name in ("fine_1", "fine_2", "coarse_1", "coarse_2")]
    sequential = train_arrays(*images, workers=1, **arguments)
    parallel = train_arrays(*images, workers=4, **arguments)

    np.testing.assert_array_equal(sequential.candidate_masks, parallel.candidate_masks)
    np.testing.assert_array_equal(sequential.patch_thresholds, parallel.patch_thresholds)


def test_example_model_stays_below_80_mib(example) -> None:
    model = train(
        example["fine_1"],
        example["fine_2"],
        example["coarse_1"],
        example["coarse_2"],
        workers=4,
    )

    assert model.nbytes < 80 * 1024**2
    assert model.candidate_masks.shape == (400 * 400, 326)
