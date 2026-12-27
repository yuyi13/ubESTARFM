"""
Script: conftest.py
Objective: Provide the paths and the small scenes that the Python tests share.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: The repository root and the example images of the package.
Outputs: Pytest fixtures.
Usage: python -m pytest tests -v
Dependencies: numpy, pytest and ubestarfm (built in place or installed).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
# The package is imported from the repository when it is not installed, and
# the reference implementations from this folder.
for folder in (ROOT, ROOT / "tests"):
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))


@pytest.fixture
def root() -> Path:
    """Return the repository root."""
    return ROOT


@pytest.fixture
def example() -> dict[str, Path]:
    """Return the paths of the five example images."""
    from ubestarfm import example_data

    return example_data()


@pytest.fixture
def small_reference_fixture() -> dict[str, np.ndarray]:
    """Return a five-by-five reference-pair fixture."""
    fine_1 = np.arange(1, 26, dtype=np.float64).reshape(5, 5)
    fine_2 = fine_1 + 100
    coarse_1 = fine_1 + 200
    coarse_2 = fine_1 + 300
    coarse_1[1, 1] = np.nan
    return {
        "fine_1": fine_1,
        "fine_2": fine_2,
        "coarse_1": coarse_1,
        "coarse_2": coarse_2,
    }


def make_scene(seed: int = 1, rows: int = 26, cols: int = 30, gaps: bool = True) -> dict:
    """Return a synthetic scene: four land cover classes, biased coarse images.

    The fine images hold blocks of four classes with texture. Each coarse
    image is the block mean of its fine image with a bias and noise, and the
    target lies between the two training dates.
    """
    rng = np.random.default_rng(seed)
    block = 4
    classes = rng.integers(0, 4, size=(rows // block + 1, cols // block + 1))
    classes = classes.repeat(block, axis=0).repeat(block, axis=1)[:rows, :cols]
    fine_1 = np.array([290.0, 296.0, 303.0, 310.0])[classes] + rng.normal(0, 0.8, (rows, cols))
    fine_2 = np.array([293.0, 301.0, 305.0, 318.0])[classes] + rng.normal(0, 0.8, (rows, cols))

    def coarsen(image: np.ndarray) -> np.ndarray:
        out = np.empty_like(image)
        for row in range(0, rows, block):
            for col in range(0, cols, block):
                part = (slice(row, row + block), slice(col, col + block))
                out[part] = image[part].mean()
        return out

    coarse_1 = coarsen(fine_1) + 2.0 + rng.normal(0, 0.3, (rows, cols))
    coarse_2 = coarsen(fine_2) + 3.5 + rng.normal(0, 0.3, (rows, cols))
    target = 0.4 * coarse_1 + 0.6 * coarse_2 + 1.0 + rng.normal(0, 0.3, (rows, cols))
    scene = {
        "fine_1": fine_1,
        "fine_2": fine_2,
        "coarse_1": coarse_1,
        "coarse_2": coarse_2,
        "target": target,
    }
    if gaps:
        for name, count in (
            ("fine_1", 5),
            ("fine_2", 4),
            ("coarse_1", 6),
            ("coarse_2", 3),
            ("target", 30),
        ):
            index = rng.choice(rows * cols, size=count, replace=False)
            scene[name].flat[index] = np.nan
    return scene


@pytest.fixture
def scene() -> dict[str, np.ndarray]:
    """Return a synthetic scene with gaps in every image."""
    return make_scene()
