"""
Script: __init__.py
Objective: Expose the public interface of the Python package ubestarfm.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: The modules of the package.
Outputs: The public names and the version.
Usage: import ubestarfm
Dependencies: numpy, rasterio and the compiled kernel ubestarfm._core.
"""

from __future__ import annotations

from ._version import __version__
from .api import (
    fit_predict_batch,
    load_model,
    predict,
    predict_batch,
    save_model,
    train,
)
from .gapfill import fill_gaps
from .io import RasterData, example_data, read_raster, validate_geometry, write_raster
from .model import DEFAULT_OPTIONS, DEFAULT_PATCH_SIZE, METHODS, FusionModel

__all__ = [
    "DEFAULT_OPTIONS",
    "DEFAULT_PATCH_SIZE",
    "METHODS",
    "FusionModel",
    "RasterData",
    "__version__",
    "example_data",
    "fill_gaps",
    "fit_predict_batch",
    "load_model",
    "predict",
    "predict_batch",
    "read_raster",
    "save_model",
    "train",
    "validate_geometry",
    "write_raster",
]
