"""
Script: test_cross_language.py
Objective: Check that R and Python give the same numbers, and that both match the 2023 output.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: The example images, run_r_fixture.R and tests/fixtures/legacy/fused_result.tif.
Outputs: Pytest assertions.
Usage: python -m pytest tests/cross_language/test_cross_language.py -v
Dependencies: numpy, pytest, rasterio, Rscript and both packages (installed).
"""

from __future__ import annotations

import datetime
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin

from ubestarfm import example_data, fill_gaps, predict, read_raster, train

ROOT = Path(__file__).resolve().parents[2]
LST = (250, 350)


def r_package_is_installed() -> bool:
    if shutil.which("Rscript") is None:
        return False
    check = subprocess.run(
        ["Rscript", "-e", "quit(status = !requireNamespace('ubestarfm', quietly = TRUE))"],
        capture_output=True,
        check=False,
    )
    return check.returncode == 0


pytestmark = pytest.mark.skipif(
    not r_package_is_installed(),
    reason="Rscript with the R package ubestarfm is needed (R CMD INSTALL r).",
)


def read_values(path: Path) -> np.ndarray:
    with rasterio.open(path) as dataset:
        return dataset.read(1, masked=True).filled(np.nan).astype(np.float64)


HOURS = 13


def hourly_values(hour: int) -> np.ndarray:
    """Return the image of one hour: a value every 6 hours, empty otherwise."""
    values = np.full((3, 4), np.nan, dtype=np.float32)
    if hour % 6 == 0:
        values[:] = 290.0 + hour + np.arange(12, dtype=np.float32).reshape(3, 4) / 4
        values[0, 0] = np.nan
    return values


def write_inputs(folder: Path) -> None:
    """Write the images that both languages read from files."""
    profile = {
        "driver": "GTiff",
        "height": 3,
        "width": 4,
        "count": 1,
        "crs": "EPSG:32755",
        "transform": from_origin(400000, 6200000, 100, 100),
    }
    # Whole numbers with a missing value, a scale and an offset.
    stored = np.array([[508, 3492, -9999, 1], [1000, 2000, 3000, -3]], dtype=np.int16)
    scaled = {**profile, "height": 2, "dtype": "int16", "nodata": -9999}
    with rasterio.open(folder / "scaled_int16.tif", "w", **scaled) as dataset:
        dataset.write(stored, 1)
        dataset.scales = (0.0001,)
        dataset.offsets = (0.5,)
    # One image per hour for the gap filling on an hourly time axis.
    for hour in range(HOURS):
        hourly = {**profile, "dtype": "float32", "nodata": -9999.0}
        with rasterio.open(folder / f"hourly_{hour:02d}.tif", "w", **hourly) as dataset:
            dataset.write(np.nan_to_num(hourly_values(hour), nan=-9999.0), 1)


@pytest.fixture(scope="module")
def r_results(tmp_path_factory) -> Path:
    folder = tmp_path_factory.mktemp("r")
    write_inputs(folder)
    subprocess.run(
        ["Rscript", str(ROOT / "tests" / "cross_language" / "run_r_fixture.R"), str(folder)],
        cwd=ROOT,
        check=True,
    )
    return folder


def assert_same(python_values: np.ndarray, r_path: Path, tolerance: float = 1e-9) -> None:
    r_values = read_values(r_path)
    np.testing.assert_array_equal(np.isnan(python_values), np.isnan(r_values))
    np.testing.assert_allclose(python_values, r_values, rtol=0, atol=tolerance, equal_nan=True)


def test_ubestarfm_agrees_in_r_python_and_the_2023_release(r_results) -> None:
    images = example_data()
    model = train(
        images["fine_1"], images["fine_2"], images["coarse_1"], images["coarse_2"], workers=4
    )
    prediction = predict(model, images["coarse_target"], value_range=LST, workers=4).values

    assert_same(prediction, r_results / "ubestarfm.tif")
    assert_same(prediction, r_results / "ubestarfm_reloaded.tif")
    # The published image is stored in single precision.
    assert_same(prediction, ROOT / "tests" / "fixtures" / "legacy" / "fused_result.tif", 1e-4)
    assert (
        int((r_results / "model_size_bytes.txt").read_text(encoding="utf-8").strip()) < 80 * 1024**2
    )


@pytest.mark.parametrize(
    ("name", "arguments"),
    [
        ("ubestarfm_uncorrected", {"method": "ubestarfm", "bias_correction": False}),
        ("estarfm", {"method": "estarfm"}),
        ("estarfm_low_threshold", {"method": "estarfm", "min_change": 1}),
        ("starfm", {"method": "starfm"}),
        ("starfm_strict", {"method": "starfm", "strict": True, "n_classes": 10}),
    ],
)
def test_the_earlier_methods_agree(r_results, name, arguments) -> None:
    images = example_data()
    model = train(
        images["fine_1"],
        images["fine_2"],
        images["coarse_1"],
        images["coarse_2"],
        window_radius=10,
        workers=4,
        **arguments,
    )
    prediction = predict(model, images["coarse_target"], value_range=LST, workers=4).values

    assert_same(prediction, r_results / f"{name}.tif")


def test_starfm_with_one_pair_agrees(r_results) -> None:
    images = example_data()
    model = train(
        fine_1=images["fine_1"],
        coarse_1=images["coarse_1"],
        method="starfm",
        window_radius=10,
        workers=4,
    )
    prediction = predict(model, images["coarse_target"], value_range=LST, workers=4).values

    assert_same(prediction, r_results / "starfm_one_pair.tif")


def test_gap_filling_agrees(r_results) -> None:
    images = example_data()
    series = [read_raster(images[name]) for name in ("coarse_1", "coarse_target", "coarse_2")]
    middle = series[1].values.copy()
    middle[99:150, 99:150] = np.nan
    series[1] = read_raster(middle, profile=series[1].profile)
    # R reads the same dates written as 20160205, 20160218 and 20160308.
    dates = ["2016-02-05", "2016-02-18", "2016-03-08"]

    linear = fill_gaps(series, dates, limit=30, workers=2)
    assert_same(linear[1].values, r_results / "fill_linear.tif")
    savgol = fill_gaps(
        series,
        method="savgol",
        window_length=3,
        polyorder=1,
        limit=None,
        replace="all",
        workers=2,
    )
    assert_same(savgol[1].values, r_results / "fill_savgol.tif")


def test_files_with_whole_numbers_scale_and_offset_are_read_alike(r_results) -> None:
    values = read_raster(r_results / "scaled_int16.tif").values

    expected = np.array([[0.5508, 0.8492, np.nan, 0.5001], [0.6, 0.7, 0.8, 0.4997]])
    np.testing.assert_allclose(values, expected, rtol=0, atol=1e-12, equal_nan=True)
    assert_same(values, r_results / "scaled_int16_read.tif", 1e-12)


@pytest.mark.parametrize("method", ["linear", "savgol"])
def test_gap_filling_agrees_on_an_hourly_axis(r_results, method) -> None:
    # A value every 6 hours and a limit of 5 hours, which is the distance of
    # hours 1, 5, 7 and 11 from one of their values.
    paths = [r_results / f"hourly_{hour:02d}.tif" for hour in range(HOURS)]
    start = datetime.datetime(2016, 2, 5)  # noqa: DTZ001
    dates = [start + datetime.timedelta(hours=hour) for hour in range(HOURS)]
    filled = fill_gaps(
        paths, dates, method=method, limit=5 / 24, extend=False, window_length=5, polyorder=2
    )

    for hour in (1, 3, 5, 6, 11):
        assert_same(filled[hour].values, r_results / f"hourly_{method}_{hour:02d}.tif")
        # Every pixel with values through time is filled; the first pixel has none.
        assert np.isfinite(filled[hour].values).sum() == 11
