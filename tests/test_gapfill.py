"""
Script: test_gapfill.py
Objective: Check the linear and the Savitzky-Golay gap filling against NumPy, SciPy and ImageFusion.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: Synthetic series and the rasters in tests/fixtures/imagefusion.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_gapfill.py -v
Dependencies: numpy, pytest, rasterio, scipy (optional) and ubestarfm.
"""

from __future__ import annotations

import datetime

import numpy as np
import pytest
import rasterio

from ubestarfm import fill_gaps
from ubestarfm.gapfill import fill_gaps_arrays


def series_with_gaps(seed=0, count=40, shape=(3, 4), share=0.25):
    rng = np.random.default_rng(seed)
    time = np.arange(count, dtype=float)
    signal = 300 + 8 * np.sin(time / 6.0)[:, None, None] + rng.normal(0, 0.5, (count, *shape))
    gaps = rng.random(signal.shape) < share
    observed = np.where(gaps, np.nan, signal)
    return observed, signal


def test_linear_matches_numpy_interpolation_inside_the_series() -> None:
    observed, _ = series_with_gaps()
    filled = fill_gaps_arrays(observed, method="linear", limit=None, extend=False)
    time = np.arange(observed.shape[0], dtype=float)

    for cell in np.ndindex(observed.shape[1:]):
        values = observed[(slice(None), *cell)]
        ok = np.isfinite(values)
        expected = np.interp(time, time[ok], values[ok])
        # Outside the first and the last valid value nothing is filled.
        expected[: np.argmax(ok)] = np.nan
        expected[len(ok) - np.argmax(ok[::-1]) :] = np.nan
        np.testing.assert_allclose(
            filled[(slice(None), *cell)], expected, rtol=0, atol=1e-10, equal_nan=True
        )
    # Valid values are returned unchanged.
    np.testing.assert_array_equal(filled[np.isfinite(observed)], observed[np.isfinite(observed)])


def test_limit_and_extend_follow_the_rule_of_imginterp() -> None:
    values = np.array([np.nan, 10.0, np.nan, np.nan, np.nan, np.nan, 22.0, np.nan]).reshape(
        -1, 1, 1
    )
    dates = [0, 1, 2, 3, 4, 5, 6, 7]

    unlimited = fill_gaps_arrays(values, dates, limit=None, extend=True).ravel()
    np.testing.assert_allclose(unlimited, [10, 10, 12.4, 14.8, 17.2, 19.6, 22, 22])

    # With a limit of 2 a gap is filled from both sides only when a valid
    # value lies within 2 on each side; one side alone gives that value.
    limited = fill_gaps_arrays(values, dates, limit=2, extend=True).ravel()
    np.testing.assert_allclose(limited, [10, 10, 10, 10, 22, 22, 22, 22])

    strict = fill_gaps_arrays(values, dates, limit=2, extend=False).ravel()
    np.testing.assert_allclose(strict, [np.nan, 10, np.nan, np.nan, np.nan, np.nan, 22, np.nan])


def test_dates_set_the_weights_and_may_be_calendar_dates() -> None:
    values = np.array([1.0, np.nan, 5.0]).reshape(-1, 1, 1)
    numbers = fill_gaps_arrays(values, [0, 1, 4], limit=None).ravel()
    days = fill_gaps_arrays(
        values,
        [datetime.date(2016, 2, 5), "2016-02-06", np.datetime64("2016-02-09")],
        limit=None,
    ).ravel()

    np.testing.assert_allclose(numbers, [1.0, 2.0, 5.0])
    np.testing.assert_allclose(days, [1.0, 2.0, 5.0])
    with pytest.raises(ValueError, match="increasing"):
        fill_gaps_arrays(values, [0, 3, 2])


def test_valid_range_turns_values_into_gaps() -> None:
    values = np.array([300.0, 0.0, 304.0]).reshape(-1, 1, 1)
    filled = fill_gaps_arrays(values, valid_range=(250, 350)).ravel()

    np.testing.assert_allclose(filled, [300.0, 302.0, 304.0])


def test_savgol_matches_scipy_on_a_complete_series() -> None:
    signal = pytest.importorskip("scipy.signal")
    _, complete = series_with_gaps(seed=3)
    for window_length, polyorder in ((5, 2), (7, 2), (11, 3)):
        smoothed = fill_gaps_arrays(
            complete,
            method="savgol",
            window_length=window_length,
            polyorder=polyorder,
            replace="all",
        )
        expected = signal.savgol_filter(complete, window_length, polyorder, axis=0, mode="interp")
        np.testing.assert_allclose(smoothed, expected, rtol=0, atol=1e-9)


def test_savgol_fills_gaps_from_the_filtered_interpolated_series() -> None:
    signal = pytest.importorskip("scipy.signal")
    observed, _ = series_with_gaps(seed=4, share=0.2)
    filled = fill_gaps_arrays(
        observed, method="savgol", window_length=7, polyorder=2, limit=None, extend=True
    )
    linear = fill_gaps_arrays(observed, method="linear", limit=None, extend=True)
    expected = np.where(
        np.isfinite(observed),
        observed,
        signal.savgol_filter(linear, 7, 2, axis=0, mode="interp"),
    )

    np.testing.assert_allclose(filled, expected, rtol=0, atol=1e-9)


def test_savgol_handles_missing_dates_and_rejects_irregular_ones() -> None:
    signal = pytest.importorskip("scipy.signal")
    _, complete = series_with_gaps(seed=5, count=30, shape=(2, 2))
    keep = np.array([i for i in range(30) if i not in (7, 8, 19)])
    dates = [datetime.date(2016, 1, 1) + datetime.timedelta(days=int(i)) for i in keep]
    filled = fill_gaps_arrays(
        complete[keep],
        dates,
        method="savgol",
        window_length=5,
        polyorder=2,
        limit=None,
        replace="all",
    )

    # The missing days are steps of the daily grid, filled linearly before
    # the filter runs.
    grid = np.full_like(complete, np.nan)
    grid[keep] = complete[keep]
    linear = fill_gaps_arrays(grid, method="linear", limit=None)
    expected = signal.savgol_filter(linear, 5, 2, axis=0, mode="interp")[keep]
    np.testing.assert_allclose(filled, expected, rtol=0, atol=1e-9)

    # Calendar dates that are 13 and 19 days apart lie on a daily grid. With
    # the middle image missing, the filter returns the straight line.
    sparse = np.stack([complete[0], np.full_like(complete[0], np.nan), complete[5]])
    sparse_dates = ["2016-02-05", "2016-02-18", "2016-03-08"]
    by_filter = fill_gaps_arrays(
        sparse, sparse_dates, method="savgol", window_length=7, polyorder=2, limit=None
    )
    by_line = fill_gaps_arrays(sparse, sparse_dates, method="linear", limit=None)
    np.testing.assert_allclose(by_filter, by_line, rtol=0, atol=1e-9)

    with pytest.raises(ValueError, match="regular grid"):
        fill_gaps_arrays(complete[:6], [0, 1, 2.3, 3, 4, 5], method="savgol", window_length=5)


def every_sixth(count: int) -> np.ndarray:
    """Return a series of one pixel with a value at every sixth step."""
    values = np.full((count, 1, 1), np.nan)
    values[::6, 0, 0] = np.arange(len(values[::6]), dtype=float)
    return values


@pytest.mark.parametrize("method", ["linear", "savgol"])
def test_a_value_exactly_at_the_limit_is_used_on_an_hourly_axis(method) -> None:
    # 49 hourly images with a value every 6 hours and a limit of 5 hours:
    # every gap has a value within the limit on both sides. In days, the
    # distances carry rounding, which must not push a value beyond the limit.
    # A date without a time zone, as users give it.
    start = datetime.datetime(2016, 2, 5)  # noqa: DTZ001
    hours = [start + datetime.timedelta(hours=hour) for hour in range(49)]
    values = every_sixth(49)
    filled = fill_gaps_arrays(
        values, hours, method=method, limit=5 / 24, extend=False, window_length=5
    )[:, 0, 0]

    assert np.isfinite(filled).all()
    if method == "linear":
        np.testing.assert_allclose(filled, np.arange(49) / 6.0, rtol=0, atol=1e-12)
    # One hour less leaves the gaps that are 5 hours from one of their values.
    shorter = fill_gaps_arrays(values, hours, method=method, limit=4 / 24, extend=False)[:, 0, 0]
    assert np.isnan(shorter).sum() == 16


def test_a_value_exactly_at_the_limit_is_used_on_an_axis_in_tenths() -> None:
    values = every_sixth(37)
    filled = fill_gaps_arrays(values, np.arange(37) / 10.0, limit=0.3, extend=False)[:, 0, 0]

    # Only the middle of two values lies within 0.3 of both.
    expected = np.full(37, np.nan)
    expected[::6] = np.arange(7.0)
    expected[3::6] = np.arange(6.0) + 0.5
    np.testing.assert_allclose(filled, expected, rtol=0, atol=1e-12, equal_nan=True)


def test_dates_as_text_are_read_in_two_forms_only() -> None:
    values = np.array([300.0, np.nan, 332.0]).reshape(3, 1, 1)
    forms = (
        ["2016-02-05", "2016-02-18", "2016-03-08"],
        ["20160205", "20160218", "20160308"],
        ["2016-02-05T00:00:00", "2016-02-18 00:00", "2016-03-08"],
        [
            datetime.date(2016, 2, 5),
            datetime.datetime(2016, 2, 18),  # noqa: DTZ001
            np.datetime64("2016-03-08"),
        ],
    )
    for dates in forms:
        filled = fill_gaps_arrays(values, dates, limit=None)
        # 13 of the 32 days lie before the gap.
        assert filled[1, 0, 0] == pytest.approx(313.0, abs=1e-12), dates

    # A day first, a year alone or a day that does not exist would be read
    # as another date without notice.
    for dates in (
        ["05-02-2016", "18-02-2016", "08-03-2016"],
        ["2016", "2017", "2018"],
        ["2016-02-05", "2016-02-30", "2016-03-08"],
        ["2016/02/05", "2016/02/18", "2016/03/08"],
    ):
        with pytest.raises(ValueError, match="not understood|not a calendar date"):
            fill_gaps_arrays(values, dates, limit=None)


def test_dates_as_numbers_that_look_like_calendar_dates_are_refused() -> None:
    values = np.array([300.0, np.nan, 332.0]).reshape(3, 1, 1)
    # 20160308 - 20160218 is 90, which is not the number of days between them.
    with pytest.raises(ValueError, match="written as numbers"):
        fill_gaps_arrays(values, [20160205, 20160218, 20160308], limit=None)
    # Days of the year and other numbers are taken as they are.
    filled = fill_gaps_arrays(values, [36, 49, 68], limit=None)
    assert filled[1, 0, 0] == pytest.approx(313.0, abs=1e-12)


def test_savgol_keeps_the_interpolated_value_where_a_window_holds_a_gap() -> None:
    time = np.arange(23, dtype=float)
    values = (300 + 0.2 * time**2).reshape(23, 1, 1)
    values[8:15] = np.nan
    filled = fill_gaps_arrays(
        values, method="savgol", window_length=5, polyorder=2, limit=2.0, extend=True
    )[:, 0, 0]

    # Steps 8 to 14 are gaps. With a limit of 2 steps, 8 and 9 take the value
    # of step 7, 13 and 14 that of step 15, and 10 to 12 stay empty. Every
    # window around the 4 filled steps holds an empty step, so no polynomial
    # is fitted there and the interpolated value stays.
    assert np.isnan(filled[10:13]).all()
    np.testing.assert_array_equal(filled[[8, 9]], values[7, 0, 0])
    np.testing.assert_array_equal(filled[[13, 14]], values[15, 0, 0])


def test_savgol_refuses_a_grid_of_too_many_steps() -> None:
    values = np.array([300.0, np.nan, 302.0, 303.0, 304.0]).reshape(5, 1, 1)
    # Seconds with one odd spacing: the common step is 1 second over 3 years.
    dates = [0, 86400, 172801, 259200, 94608000]
    with pytest.raises(ValueError, match="more than 1,000,000 steps"):
        fill_gaps_arrays(values, dates, method="savgol", window_length=3, polyorder=1)


def test_fill_gaps_reads_and_writes_rasters(example, tmp_path) -> None:
    sources = [example["coarse_1"], example["coarse_target"], example["coarse_2"]]
    with rasterio.open(sources[1]) as dataset:
        profile = dataset.profile
        middle = dataset.read(1).astype(float)
    middle[100:150, 100:150] = np.nan
    gap_path = tmp_path / "with_gap.tif"
    with rasterio.open(gap_path, "w", **profile) as dataset:
        dataset.write(np.where(np.isfinite(middle), middle, profile["nodata"]).astype("float32"), 1)

    outputs = [tmp_path / f"filled_{index}.tif" for index in range(3)]
    filled = fill_gaps(
        [sources[0], gap_path, sources[2]],
        ["2016-02-05", "2016-02-18", "2016-03-08"],
        limit=30,
        output_paths=outputs,
    )

    assert np.isfinite(filled[1].values[100:150, 100:150]).all()
    with rasterio.open(outputs[1]) as dataset:
        written = dataset.read(1, masked=True)
        assert dataset.transform == profile["transform"]
    assert not written.mask.any()
    with pytest.raises(FileExistsError):
        fill_gaps([sources[0], gap_path, sources[2]], output_paths=outputs)


def read_bands(path):
    with rasterio.open(path) as dataset:
        values = dataset.read().astype(np.float64)
        values[values == dataset.nodata] = np.nan
        return values


def test_linear_reproduces_imginterp_of_imagefusion(root) -> None:
    folder = root / "tests" / "fixtures" / "imagefusion"
    days = [68, 77, 93, 100]
    stack = np.stack([read_bands(folder / f"landsat_unfilled_2020{day:03d}.tif") for day in days])
    reference = read_bands(folder / "reference_imginterp_2020077.tif")

    # ImageFusion ran with a limit of 15 days and values below -1 as gaps.
    for band in range(stack.shape[1]):
        filled = fill_gaps_arrays(stack[:, band], days, limit=15, valid_range=(-1, np.inf))[1]
        np.testing.assert_array_equal(np.isnan(filled), np.isnan(reference[band]))
        np.testing.assert_allclose(filled, reference[band], rtol=0, atol=1e-3, equal_nan=True)
        assert np.isnan(filled).sum() < np.isnan(stack[1, band]).sum()
