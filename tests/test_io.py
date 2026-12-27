"""
Script: test_io.py
Objective: Check that rasters are read as float64 arrays and that grids are compared.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: The example images of the package and in-memory RasterData objects.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_io.py -v
Dependencies: numpy, pytest, rasterio and ubestarfm.
"""

from __future__ import annotations

import numpy as np
import pytest
import rasterio
from rasterio.crs import CRS
from rasterio.transform import from_origin

from ubestarfm.io import RasterData, read_raster, validate_geometry


def test_read_raster_returns_float64_row_major_array(example) -> None:
    raster = read_raster(example["coarse_target"])

    assert raster.values.shape == (400, 400)
    assert raster.values.dtype == np.float64
    assert raster.values.flags.c_contiguous
    assert raster.values[0, 0] == pytest.approx(312.74, abs=1e-4)
    assert np.isfinite(raster.values).all()


def test_geometry_mismatch_is_rejected() -> None:
    first = RasterData(
        values=np.ones((3, 3), dtype=np.float64),
        profile={
            "height": 3,
            "width": 3,
            "transform": from_origin(0, 3, 1, 1),
            "crs": CRS.from_epsg(4326),
            "nodata": np.nan,
            "dtype": "float64",
            "count": 1,
            "driver": "GTiff",
        },
    )
    second = RasterData(
        values=np.ones((4, 3), dtype=np.float64),
        profile={
            **first.profile,
            "height": 4,
            "transform": from_origin(0, 4, 1, 1),
        },
    )

    with pytest.raises(ValueError, match="same dimensions, transform, and CRS"):
        validate_geometry([first, second])


def test_geometry_accepts_floating_point_equivalent_transforms() -> None:
    first = RasterData(
        values=np.ones((2, 2), dtype=np.float64),
        profile={
            "height": 2,
            "width": 2,
            "transform": from_origin(146, -34.8, 0.001, 0.001),
            "crs": CRS.from_epsg(4326),
            "nodata": np.nan,
            "dtype": "float64",
            "count": 1,
            "driver": "GTiff",
        },
    )
    second = RasterData(
        values=np.ones((2, 2), dtype=np.float64),
        profile={
            **first.profile,
            "transform": from_origin(
                146,
                -34.8,
                0.001,
                0.001 + 2e-17,
            ),
        },
    )

    validate_geometry([first, second])


def write_test_raster(path, values, nodata=None, scale=None, offset=None):
    """Write a small GeoTIFF of the given type on a 100 m grid."""
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=values.shape[0],
        width=values.shape[1],
        count=1,
        dtype=values.dtype,
        crs=CRS.from_epsg(32755),
        transform=from_origin(400000, 6200000, 100, 100),
        nodata=nodata,
    ) as dataset:
        dataset.write(values, 1)
        if scale is not None:
            dataset.scales = (scale,)
            dataset.offsets = (offset,)
    return path


@pytest.mark.parametrize(
    ("dtype", "nodata"), [("int16", -9999), ("uint16", 0), ("uint8", 255), ("float32", -9999.0)]
)
def test_missing_values_of_whole_number_images_are_read(tmp_path, dtype, nodata) -> None:
    values = np.arange(1, 13).reshape(3, 4).astype(dtype)
    values[1, 2] = nodata
    raster = read_raster(write_test_raster(tmp_path / "image.tif", values, nodata=nodata))

    assert raster.values.dtype == np.float64
    assert np.isnan(raster.values[1, 2])
    expected = np.arange(1, 13, dtype=np.float64).reshape(3, 4)
    expected[1, 2] = np.nan
    np.testing.assert_array_equal(raster.values, expected)


def test_whole_number_image_without_missing_value_is_read(tmp_path) -> None:
    values = np.arange(12, dtype=np.int16).reshape(3, 4)
    raster = read_raster(write_test_raster(tmp_path / "image.tif", values))

    np.testing.assert_array_equal(raster.values, values.astype(np.float64))


def test_scale_and_offset_of_a_file_give_the_physical_values(tmp_path) -> None:
    stored = np.array([[508, 3492, -9999], [1000, 2000, 3000]], dtype=np.int16)
    path = write_test_raster(tmp_path / "image.tif", stored, nodata=-9999, scale=0.0001, offset=0.5)
    raster = read_raster(path)

    expected = np.array([[0.5508, 0.8492, np.nan], [0.6, 0.7, 0.8]])
    np.testing.assert_allclose(raster.values, expected, rtol=0, atol=1e-12, equal_nan=True)


def grid(shift_east: float = 0.0, shift_north: float = 0.0, pixel: float = 100.0) -> RasterData:
    return RasterData(
        values=np.ones((3, 4), dtype=np.float64),
        profile={
            "height": 3,
            "width": 4,
            "transform": from_origin(400000 + shift_east, 6200000 + shift_north, pixel, pixel),
            "crs": CRS.from_epsg(32755),
            "count": 1,
        },
    )


@pytest.mark.parametrize("shift", [1e-9, 1.0, 9.0])
def test_grids_within_a_tenth_of_a_pixel_count_as_one_grid(shift) -> None:
    # Coordinates written by different programs differ in their last digits.
    validate_geometry([grid(), grid(shift_east=shift)])
    validate_geometry([grid(), grid(shift_north=-shift)])


@pytest.mark.parametrize(
    "other", [grid(shift_east=11.0), grid(shift_north=11.0), grid(pixel=104.0)]
)
def test_grids_further_apart_are_rejected(other) -> None:
    with pytest.raises(ValueError, match="same dimensions, transform, and CRS"):
        validate_geometry([grid(), other])
