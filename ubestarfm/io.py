"""
Script: io.py
Objective: Read, check and write single-layer rasters, and locate the example images.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: Raster paths, Rasterio datasets, NumPy arrays and raster profiles.
Outputs: RasterData values with their profiles, and GeoTIFF files.
Usage: Imported by the ubestarfm package.
Dependencies: numpy and rasterio.
"""

from __future__ import annotations

import os
import tempfile
from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from typing import Any

import numpy as np
import rasterio
from rasterio.io import DatasetReader

#: Example images of the package: land surface temperature (K) around Yanco,
#: New South Wales, on a grid of 400 x 400 pixels of 0.001 degrees.
_EXAMPLE_FILES = {
    "fine_1": "Landsat_LST_cloudrm_20160205.tif",
    "fine_2": "Landsat_LST_cloudrm_20160308.tif",
    "coarse_1": "MOD11A1_LST_cloudrm_20160205.tif",
    "coarse_2": "MOD11A1_LST_cloudrm_20160308.tif",
    "coarse_target": "MOD11A1_LST_cloudrm_20160218.tif",
}


def example_data() -> dict[str, Path]:
    """Return the paths of the five example images.

    The keys are `fine_1`, `fine_2`, `coarse_1`, `coarse_2` (Landsat and
    MODIS on 5 February and 8 March 2016) and `coarse_target` (MODIS on
    18 February 2016).
    """
    folder = Path(__file__).resolve().parent / "data"
    paths = {key: folder / name for key, name in _EXAMPLE_FILES.items()}
    missing = [str(path) for path in paths.values() if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Example images are missing: {', '.join(missing)}")
    return paths


@dataclass(frozen=True, slots=True)
class RasterData:
    """A two-dimensional float64 raster array and its spatial profile."""

    values: np.ndarray
    profile: dict[str, Any]

    def __post_init__(self) -> None:
        values = np.ascontiguousarray(self.values, dtype=np.float64)
        if values.ndim != 2:
            raise ValueError("Raster values must be a two-dimensional array.")

        profile = dict(self.profile)
        if int(profile.get("height", -1)) != values.shape[0]:
            raise ValueError("Raster profile height does not match its values.")
        if int(profile.get("width", -1)) != values.shape[1]:
            raise ValueError("Raster profile width does not match its values.")
        if profile.get("transform") is None or profile.get("crs") is None:
            raise ValueError("Raster profile must contain a transform and CRS.")

        object.__setattr__(self, "values", values)
        object.__setattr__(self, "profile", profile)


def _read_dataset(dataset: DatasetReader) -> RasterData:
    if dataset.count != 1:
        raise ValueError("Raster inputs must contain exactly one layer.")
    masked = dataset.read(1, masked=True)
    # Whole numbers become float64 first, since they cannot hold a missing value.
    values = np.ascontiguousarray(masked.astype(np.float64).filled(np.nan))
    # A scale and an offset stored with the file give the physical values, as terra applies them.
    scale, offset = dataset.scales[0], dataset.offsets[0]
    if scale is not None and offset is not None and (scale != 1.0 or offset != 0.0):
        values = values * float(scale) + float(offset)
    values[~np.isfinite(values)] = np.nan
    profile = dataset.profile.copy()
    profile.update(height=dataset.height, width=dataset.width, count=1)
    return RasterData(values=values, profile=profile)


def read_raster(
    source: str | PathLike[str] | DatasetReader | np.ndarray | RasterData,
    *,
    profile: dict[str, Any] | None = None,
) -> RasterData:
    """Read one raster layer or validate an in-memory array."""
    if isinstance(source, RasterData):
        return source

    if isinstance(source, np.ndarray):
        if profile is None:
            raise ValueError("An explicit raster profile is required for arrays.")
        values = np.ascontiguousarray(source, dtype=np.float64)
        values[~np.isfinite(values)] = np.nan
        return RasterData(values=values, profile=profile)

    if isinstance(source, DatasetReader):
        return _read_dataset(source)

    path = Path(source)
    with rasterio.open(path) as dataset:
        return _read_dataset(dataset)


#: Largest difference between the corners of two grids that count as one grid,
#: as a share of the pixel width. It is the default of terra, which the R
#: package uses, and it lets through the rounding of coordinates in a file.
GRID_TOLERANCE = 0.1


def _corners(raster: RasterData) -> np.ndarray:
    """Return the map coordinates of the four corners of a raster."""
    rows, cols = raster.values.shape
    transform = raster.profile["transform"]
    return np.array([transform * corner for corner in ((0, 0), (cols, 0), (0, rows), (cols, rows))])


def validate_geometry(rasters: list[RasterData]) -> None:
    """Require one grid: the same size, corners and coordinate system.

    The corners may differ by up to a tenth of the pixel width.
    """
    if len(rasters) < 2:
        return

    first = rasters[0]
    transform = first.profile["transform"]
    tolerance = GRID_TOLERANCE * float(np.hypot(transform.a, transform.d))
    first_corners = _corners(first)
    for raster in rasters[1:]:
        shape_matches = raster.values.shape == first.values.shape
        corners_match = shape_matches and bool(
            np.all(np.abs(_corners(raster) - first_corners) <= tolerance)
        )
        crs_matches = raster.profile["crs"] == first.profile["crs"]
        if not (shape_matches and corners_match and crs_matches):
            raise ValueError("All rasters must have the same dimensions, transform, and CRS.")


def replace_file(temporary_path: Path, path: Path) -> None:
    """Move a completed temporary file to its destination, readable as usual.

    A temporary file is private to its owner; the destination takes the
    permissions that the process gives to any new file.
    """
    mask = os.umask(0)
    os.umask(mask)
    os.chmod(temporary_path, 0o666 & ~mask)
    os.replace(temporary_path, path)


def write_raster(
    raster: RasterData,
    output_path: str | PathLike[str],
    *,
    overwrite: bool = False,
) -> Path:
    """Write a raster as a float32 GeoTIFF, complete or not at all."""
    path = Path(output_path)
    if path.exists() and not overwrite:
        raise FileExistsError(f"Output already exists: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    profile = dict(raster.profile)
    nodata = profile.get("nodata")
    if nodata is None or not np.isfinite(nodata):
        nodata = -3.4e38
    profile.update(
        driver="GTiff",
        height=raster.values.shape[0],
        width=raster.values.shape[1],
        count=1,
        dtype="float32",
        nodata=nodata,
    )
    # The file is written beside its destination and renamed when complete.
    with tempfile.NamedTemporaryFile(
        prefix=f".{path.name}-",
        suffix=".tif",
        dir=path.parent,
        delete=False,
    ) as stream:
        temporary_path = Path(stream.name)
    try:
        with rasterio.open(temporary_path, "w", **profile) as dataset:
            values = np.where(np.isfinite(raster.values), raster.values, nodata)
            dataset.write(values.astype(np.float32), 1)
        replace_file(temporary_path, path)
    finally:
        temporary_path.unlink(missing_ok=True)
    return path
