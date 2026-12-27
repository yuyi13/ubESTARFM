"""
Script: api.py
Objective: Train a fusion model, predict target dates with it, and save or load it.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: Training and target rasters or arrays, model files, and the options of a method.
Outputs: FusionModel objects, RasterData predictions, NPZ model files and GeoTIFFs.
Usage: Imported by the ubestarfm package.
Dependencies: numpy, rasterio and the compiled kernel ubestarfm._core.
"""

from __future__ import annotations

import json
import os
import tempfile
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any

import numpy as np
from affine import Affine
from rasterio.crs import CRS
from rasterio.transform import from_origin

from . import _core
from ._version import __version__
from .io import RasterData, read_raster, replace_file, validate_geometry, write_raster
from .model import (
    DEFAULT_PATCH_SIZE,
    METHODS,
    SCHEMA_VERSION,
    FusionModel,
    resolve_options,
)


def _default_profile(rows: int, cols: int) -> dict[str, Any]:
    return {
        "driver": "GTiff",
        "height": rows,
        "width": cols,
        "count": 1,
        "dtype": "float64",
        "crs": CRS.from_epsg(4326),
        "transform": from_origin(0, rows, 1, 1),
        "nodata": np.nan,
    }


def _positive_integer(value: Any, name: str) -> int:
    number = int(value)
    if number < 1:
        raise ValueError(f"{name} must be a positive integer.")
    return number


def train_arrays(
    fine_1: np.ndarray,
    fine_2: np.ndarray | None = None,
    coarse_1: np.ndarray | None = None,
    coarse_2: np.ndarray | None = None,
    *,
    method: str = "ubestarfm",
    window_radius: int = 25,
    patch_size: int | None = None,
    workers: int = 1,
    profile: dict[str, Any] | None = None,
    **options: Any,
) -> FusionModel:
    """Train a model from aligned two-dimensional arrays.

    See `train()` for the arguments. `profile` is the spatial profile that
    the predictions take; without it the model carries a placeholder.
    """
    if method not in METHODS:
        raise ValueError(f"method must be one of {', '.join(METHODS)}.")
    resolved = resolve_options(method, options)
    window_radius = _positive_integer(window_radius, "window_radius")
    workers = _positive_integer(workers, "workers")

    if coarse_1 is None:
        raise ValueError("coarse_1 is required.")
    if (fine_2 is None) != (coarse_2 is None):
        raise ValueError("fine_2 and coarse_2 must be given together.")
    if fine_2 is None:
        if method != "starfm":
            raise ValueError(f"{method} needs two pairs of images; only starfm takes one pair.")
        images = [fine_1, coarse_1]
    else:
        images = [fine_1, fine_2, coarse_1, coarse_2]

    shapes = {np.shape(image) for image in images}
    if len(shapes) != 1 or len(next(iter(shapes))) != 2:
        raise ValueError("All training arrays must be two-dimensional and of one shape.")
    references = np.ascontiguousarray(np.stack(images), dtype=np.float64)
    references[~np.isfinite(references)] = np.nan
    rows, cols = references.shape[1:]
    if not np.all(np.isfinite(references), axis=0).any():
        raise ValueError("The training images share no valid pixel.")

    if patch_size is None:
        patch_size = DEFAULT_PATCH_SIZE[method]
    # One patch for the whole image.
    patch_size = (
        max(rows, cols) if patch_size is None else _positive_integer(patch_size, "patch_size")
    )

    trained = _core.train(
        references,
        window_radius,
        patch_size,
        resolved["n_classes"],
        # ESTARFM and ubESTARFM divide by n - 1 (IDL, R); STARFM by n.
        method != "starfm",
        method != "starfm",
        workers,
    )
    return FusionModel(
        schema_version=SCHEMA_VERSION,
        package_version=__version__,
        method=method,
        options=resolved,
        reference_values=references,
        reference_valid=trained["valid"].astype(np.bool_),
        candidate_masks=trained["masks"],
        patch_thresholds=trained["thresholds"],
        profile=_default_profile(rows, cols) if profile is None else dict(profile),
        window_radius=window_radius,
        patch_size=patch_size,
    )


def train(
    fine_1,
    fine_2=None,
    coarse_1=None,
    coarse_2=None,
    *,
    method: str = "ubestarfm",
    window_radius: int = 25,
    patch_size: int | None = None,
    workers: int = 1,
    **options: Any,
) -> FusionModel:
    """Train a model on one or two dates that have a fine and a coarse image.

    Parameters
    ----------
    fine_1, coarse_1 : path, rasterio dataset or RasterData
        Fine and coarse image of the first training date, on the same grid.
    fine_2, coarse_2 : path, rasterio dataset or RasterData, optional
        Images of the second training date. `ubestarfm` and `estarfm` need
        them; `starfm` also works with one date.
    method : {"ubestarfm", "estarfm", "starfm"}
        `ubestarfm` (Yu et al., 2023) corrects the bias locally; `estarfm`
        (Zhu et al., 2010) and `starfm` (Gao et al., 2006) are the earlier
        methods of the family.
    window_radius : int
        Radius of the moving window in pixels; 25 gives 51 x 51 pixels.
    patch_size : int, optional
        Side of the patches within which the threshold of similarity is
        calculated. Defaults: 200 (`ubestarfm`), 500 (`estarfm`), the whole
        image (`starfm`), as in the sources of the methods.
    workers : int
        Number of threads.
    **options
        Options of the method, see `ubestarfm.DEFAULT_OPTIONS`:
        `n_classes` (the threshold of similarity is twice the standard
        deviation divided by it); for `ubestarfm`, `bias_correction`; for
        `estarfm`, `conversion` ("regression" or "none") and `min_change`;
        for `starfm`, `fine_uncertainty`, `coarse_uncertainty`, `strict` and
        `temporal_weight`. docs/algorithms.md explains each one.
    """
    sources = (
        [fine_1, coarse_1]
        if fine_2 is None and coarse_2 is None
        else [
            fine_1,
            fine_2,
            coarse_1,
            coarse_2,
        ]
    )
    if any(source is None for source in sources):
        raise ValueError("Give fine_1 and coarse_1, and fine_2 and coarse_2 together.")
    rasters = [read_raster(source) for source in sources]
    validate_geometry(rasters)
    values = [raster.values for raster in rasters]
    if len(values) == 2:
        arrays = {"fine_1": values[0], "coarse_1": values[1]}
    else:
        arrays = {
            "fine_1": values[0],
            "fine_2": values[1],
            "coarse_1": values[2],
            "coarse_2": values[3],
        }
    return train_arrays(
        **arrays,
        method=method,
        window_radius=window_radius,
        patch_size=patch_size,
        workers=workers,
        profile=rasters[0].profile,
        **options,
    )


def unpack_candidates(
    model: FusionModel,
    *,
    row: int,
    col: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Return the rows and columns of the similar pixels of one pixel (from 0)."""
    if model.method == "starfm":
        raise ValueError("A starfm model stores no similar pixels.")
    rows, cols = model.shape
    if row < 0 or row >= rows or col < 0 or col >= cols:
        raise ValueError("row and col must identify a pixel of the model.")
    side = 2 * model.window_radius + 1
    bits = np.unpackbits(model.candidate_masks[row * cols + col], bitorder="little")[: side * side]
    set_bits = np.flatnonzero(bits)
    delta_col = set_bits // side - model.window_radius
    delta_row = set_bits % side - model.window_radius
    return (
        (row + delta_row).astype(np.int32),
        (col + delta_col).astype(np.int32),
    )


def _validate_value_range(value_range: Sequence[float]) -> tuple[float, float]:
    if value_range is None or len(value_range) != 2:
        raise ValueError("value_range must give the lower and the upper bound of the variable.")
    value_min, value_max = float(value_range[0]), float(value_range[1])
    if np.isnan(value_min) or np.isnan(value_max) or value_min >= value_max:
        raise ValueError("value_range must contain increasing bounds.")
    return value_min, value_max


def predict_arrays(
    model: FusionModel,
    coarse_targets: Sequence[np.ndarray],
    value_range: Sequence[float],
    *,
    workers: int = 1,
) -> list[np.ndarray]:
    """Predict one or more aligned target arrays. See `predict()`."""
    value_min, value_max = _validate_value_range(value_range)
    workers = _positive_integer(workers, "workers")
    if len(coarse_targets) < 1:
        raise ValueError("coarse_targets must contain at least one array.")
    targets = np.ascontiguousarray(np.stack(coarse_targets), dtype=np.float64)
    targets[~np.isfinite(targets)] = np.nan
    if targets.ndim != 3 or targets.shape[1:] != model.shape:
        raise ValueError("All target arrays must match the images of the model.")

    options = model.options
    valid = model.reference_valid.astype(np.uint8)
    if model.method == "starfm":
        span = value_max - value_min
        if not np.isfinite(span):
            raise ValueError("starfm needs a finite value_range.")
        # 0.5% of the range: 50 for reflectance stored as 0-10000.
        default_uncertainty = 0.005 * span
        fine_uncertainty = options["fine_uncertainty"]
        coarse_uncertainty = options["coarse_uncertainty"]
        temporal_weight = options["temporal_weight"]
        predictions = _core.predict_starfm(
            model.reference_values,
            valid,
            model.patch_thresholds,
            model.patch_size,
            targets,
            model.window_radius,
            options["strict"],
            model.pairs == 2 if temporal_weight is None else temporal_weight,
            default_uncertainty if fine_uncertainty is None else fine_uncertainty,
            default_uncertainty if coarse_uncertainty is None else coarse_uncertainty,
            10000.0 / span,
            workers,
        )
    else:
        regression = model.method == "estarfm" and options["conversion"] == "regression"
        min_change = 0.0
        if regression:
            min_change = options["min_change"]
            if min_change is None:
                # 2% of the upper bound, as in the code of Zhu.
                if not np.isfinite(value_max):
                    raise ValueError("estarfm needs a finite value_range or the option min_change.")
                min_change = 0.02 * value_max
        predictions = _core.predict_estarfm(
            model.reference_values,
            valid,
            model.candidate_masks,
            targets,
            model.window_radius,
            model.method == "ubestarfm" and options["bias_correction"],
            regression,
            min_change,
            # Rule for an abnormal similarity: that of the 2023 release for
            # ubESTARFM, that of the code of 2018 for ESTARFM (see
            # cpp/include/ubestarfm/estarfm.hpp).
            0 if model.method == "ubestarfm" else 1,
            value_min,
            value_max,
            workers,
        )
    return [predictions[index] for index in range(predictions.shape[0])]


def _model_raster(model: FusionModel) -> RasterData:
    values = np.empty(model.shape, dtype=np.float64)
    return RasterData(values=values, profile=model.profile)


def predict_batch(
    model: FusionModel,
    coarse_targets: Iterable,
    *,
    value_range: Sequence[float],
    output_paths: Sequence[str | os.PathLike[str]] | None = None,
    overwrite: bool = False,
    workers: int = 1,
) -> list[RasterData]:
    """Predict several target dates with one model. See `predict()`."""
    inputs = [read_raster(source) for source in coarse_targets]
    if not inputs:
        raise ValueError("coarse_targets must contain at least one raster.")
    validate_geometry([_model_raster(model), *inputs])
    if output_paths is not None and len(output_paths) != len(inputs):
        raise ValueError("output_paths must contain one path per target.")

    matrices = predict_arrays(
        model,
        [raster.values for raster in inputs],
        value_range,
        workers=workers,
    )
    predictions = [RasterData(values=matrix, profile=dict(model.profile)) for matrix in matrices]
    if output_paths is not None:
        for prediction, output_path in zip(predictions, output_paths, strict=True):
            write_raster(prediction, output_path, overwrite=overwrite)
    return predictions


def predict(
    model: FusionModel,
    coarse_target,
    *,
    value_range: Sequence[float],
    output_path: str | os.PathLike[str] | None = None,
    overwrite: bool = False,
    workers: int = 1,
) -> RasterData:
    """Predict the fine image of one target date.

    Parameters
    ----------
    model : FusionModel
        A model from `train()` or `load_model()`.
    coarse_target : path, rasterio dataset or RasterData
        Coarse image of the target date, on the grid of the model.
    value_range : (float, float)
        Plausible range of the variable, for example (250, 350) for land
        surface temperature in kelvin, (-1, 1) for a vegetation index or
        (0, 10000) for scaled reflectance. `ubestarfm` and `estarfm` replace
        a prediction at or beyond these bounds by the weighted mean of the
        similar fine pixels; `estarfm` and `starfm` also scale their
        thresholds with it.
    output_path : path, optional
        GeoTIFF to write.
    overwrite : bool
        Whether an existing file may be replaced.
    workers : int
        Number of threads.
    """
    paths = None if output_path is None else [output_path]
    return predict_batch(
        model,
        [coarse_target],
        value_range=value_range,
        output_paths=paths,
        overwrite=overwrite,
        workers=workers,
    )[0]


def fit_predict_batch(
    fine_1,
    fine_2,
    coarse_1,
    coarse_2,
    coarse_targets: Iterable,
    *,
    value_range: Sequence[float],
    output_paths: Sequence[str | os.PathLike[str]] | None = None,
    overwrite: bool = False,
    workers: int = 1,
    **training: Any,
) -> list[RasterData]:
    """Train on the given dates and predict a batch of target dates.

    `training` takes the arguments of `train()`: `method`, `window_radius`,
    `patch_size` and the options of the method.
    """
    model = train(fine_1, fine_2, coarse_1, coarse_2, workers=workers, **training)
    return predict_batch(
        model,
        coarse_targets,
        value_range=value_range,
        output_paths=output_paths,
        overwrite=overwrite,
        workers=workers,
    )


def _profile_to_json(profile: dict[str, Any]) -> dict[str, Any]:
    transform = profile["transform"]
    crs = profile["crs"]
    nodata = profile.get("nodata")
    return {
        "driver": profile.get("driver", "GTiff"),
        "height": int(profile["height"]),
        "width": int(profile["width"]),
        "count": 1,
        "dtype": str(profile.get("dtype", "float32")),
        "transform": list(transform)[:6],
        "crs_wkt": crs.to_wkt(),
        "nodata": None if nodata is None or not np.isfinite(nodata) else float(nodata),
    }


def _profile_from_json(profile: dict[str, Any]) -> dict[str, Any]:
    nodata = profile["nodata"]
    return {
        "driver": profile["driver"],
        "height": int(profile["height"]),
        "width": int(profile["width"]),
        "count": 1,
        "dtype": profile["dtype"],
        "transform": Affine(*profile["transform"]),
        "crs": CRS.from_wkt(profile["crs_wkt"]),
        "nodata": np.nan if nodata is None else float(nodata),
    }


def save_model(
    model: FusionModel,
    path: str | os.PathLike[str],
) -> Path:
    """Save a model as a compressed NumPy archive (.npz), for Python."""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    metadata = {
        "schema_version": model.schema_version,
        "package_version": model.package_version,
        "method": model.method,
        "options": model.options,
        "profile": _profile_to_json(model.profile),
        "window_radius": model.window_radius,
        "patch_size": model.patch_size,
    }
    with tempfile.NamedTemporaryFile(
        prefix=f".{destination.name}-",
        suffix=".npz",
        dir=destination.parent,
        delete=False,
    ) as stream:
        temporary_path = Path(stream.name)
    try:
        np.savez_compressed(
            temporary_path,
            reference_values=model.reference_values,
            reference_valid=model.reference_valid,
            candidate_masks=model.candidate_masks,
            patch_thresholds=model.patch_thresholds,
            metadata_json=np.array(json.dumps(metadata)),
        )
        replace_file(temporary_path, destination)
    finally:
        temporary_path.unlink(missing_ok=True)
    return destination.resolve()


def load_model(path: str | os.PathLike[str]) -> FusionModel:
    """Load and check a model saved by `save_model()`."""
    with np.load(path, allow_pickle=False) as stored:
        metadata = json.loads(str(stored["metadata_json"].item()))
        if int(metadata["schema_version"]) != SCHEMA_VERSION:
            raise ValueError(
                f"The model file has version {metadata['schema_version']}; train the model again."
            )
        return FusionModel(
            schema_version=int(metadata["schema_version"]),
            package_version=str(metadata["package_version"]),
            method=str(metadata["method"]),
            options=dict(metadata["options"]),
            reference_values=stored["reference_values"],
            reference_valid=stored["reference_valid"],
            candidate_masks=stored["candidate_masks"],
            patch_thresholds=stored["patch_thresholds"],
            profile=_profile_from_json(metadata["profile"]),
            window_radius=int(metadata["window_radius"]),
            patch_size=int(metadata["patch_size"]),
        )
