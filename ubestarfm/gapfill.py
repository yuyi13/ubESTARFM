"""
Script: gapfill.py
Objective: Fill the gaps of an image time series before or after a fusion.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: A time series of aligned rasters or arrays, with their dates.
Outputs: The series with its gaps filled, as arrays, RasterData or GeoTIFFs.
Usage: Imported by the ubestarfm package.
Dependencies: numpy, rasterio and the compiled kernel ubestarfm._core.
"""

from __future__ import annotations

import os
import re
from collections.abc import Sequence
from typing import Any

import numpy as np

from . import _core
from .io import RasterData, read_raster, validate_geometry, write_raster

GAP_METHODS = ("linear", "savgol")


#: Largest number of steps of the regular grid that the filter works on.
MAX_GRID_STEPS = 1_000_000

_ISO_DATE = re.compile(r"\d{4}-\d{2}-\d{2}([T ]\d{2}:\d{2}(:\d{2}(\.\d+)?)?)?")
_COMPACT_DATE = re.compile(r"\d{8}")


def _calendar_date(entry: Any) -> np.datetime64:
    """Read one calendar date; text has to be written as 2016-02-18 or 20160218."""
    if isinstance(entry, str):
        text = entry.strip()
        if _COMPACT_DATE.fullmatch(text):
            text = f"{text[:4]}-{text[4:6]}-{text[6:]}"
        elif not _ISO_DATE.fullmatch(text):
            raise ValueError(
                f"The date {entry!r} is not understood. Write a date as 2016-02-18 or "
                "20160218, with a time as 2016-02-18T10:30:00, or give a date object."
            )
        entry = text.replace(" ", "T")
    try:
        return np.datetime64(entry, "s")
    except (TypeError, ValueError) as error:
        raise ValueError(f"The date {entry!r} is not a calendar date.") from error


def _looks_like_compact_dates(numbers: np.ndarray) -> bool:
    """Whether every number reads as a calendar date written as YYYYMMDD."""
    if not np.all(np.isfinite(numbers)) or np.any(numbers != np.rint(numbers)):
        return False
    if np.any(numbers < 10000101) or np.any(numbers > 99991231):
        return False
    try:
        for number in numbers:
            _calendar_date(f"{int(number):08d}")
    except ValueError:
        return False
    return True


def _time_axis(dates: Sequence[Any] | None, count: int) -> np.ndarray:
    """Return the dates as increasing numbers, from 0 (days for calendar dates)."""
    if dates is None:
        return np.arange(count, dtype=np.float64)
    if len(dates) != count:
        raise ValueError("dates must have one entry per image.")
    array = np.asarray(dates)
    if array.dtype.kind in "iuf":
        times = array.astype(np.float64)
        if _looks_like_compact_dates(times):
            raise ValueError(
                "dates look like calendar dates written as numbers (YYYYMMDD), whose "
                "differences are not days. Give them as text, such as '20160218', "
                "or as date objects."
            )
    else:
        stamps = np.array([_calendar_date(entry) for entry in dates], dtype="datetime64[s]")
        times = (stamps - stamps[0]) / np.timedelta64(1, "D")
    if not np.all(np.isfinite(times)) or np.any(np.diff(times) <= 0):
        raise ValueError("dates must be in increasing order, without repeats.")
    return np.ascontiguousarray(times, dtype=np.float64)


def _grid_step(times: np.ndarray) -> float:
    """Return the step of the regular grid that holds every date.

    For spacings in whole numbers, such as days, this is their greatest
    common divisor: images on days 0, 13 and 32 lie on a daily grid. For
    other spacings it is the smallest one.
    """
    spacings = np.diff(times)
    if spacings.size == 0:
        return 1.0
    whole = np.rint(spacings)
    if np.allclose(spacings, whole, rtol=0, atol=1e-9):
        return float(np.gcd.reduce(whole.astype(np.int64)))
    return float(spacings.min())


def fill_gaps_arrays(
    values: np.ndarray,
    dates: Sequence[Any] | None = None,
    *,
    method: str = "linear",
    limit: float | None = 5,
    extend: bool = True,
    valid_range: Sequence[float] | None = None,
    window_length: int = 7,
    polyorder: int = 2,
    replace: str = "gaps",
    workers: int = 1,
) -> np.ndarray:
    """Fill the gaps of a series of aligned arrays. See `fill_gaps()`.

    `values` has the shape (time, rows, cols); the result has the same shape.
    """
    if method not in GAP_METHODS:
        raise ValueError(f"method must be one of {', '.join(GAP_METHODS)}.")
    series = np.array(values, dtype=np.float64, order="C")
    if series.ndim != 3:
        raise ValueError("values must have the shape (time, rows, cols).")
    count = series.shape[0]
    times = _time_axis(dates, count)
    if valid_range is not None:
        lower, upper = float(valid_range[0]), float(valid_range[1])
        if not lower < upper:
            raise ValueError("valid_range must contain increasing bounds.")
        with np.errstate(invalid="ignore"):
            series[(series < lower) | (series > upper)] = np.nan
    series[~np.isfinite(series)] = np.nan
    limit = np.inf if limit is None else float(limit)
    if not limit >= 0:
        raise ValueError("limit must not be negative.")
    workers = int(workers)
    if workers < 1:
        raise ValueError("workers must be a positive integer.")

    flat = series.reshape(count, -1)
    if method == "linear":
        filled = _core.fill_linear(flat, times, limit, bool(extend), workers)
        return filled.reshape(series.shape)

    if replace not in {"gaps", "all"}:
        raise ValueError("replace must be 'gaps' or 'all'.")
    window_length = int(window_length)
    polyorder = int(polyorder)
    if window_length < 3 or window_length % 2 == 0:
        raise ValueError("window_length must be an odd number of at least 3.")
    if polyorder < 0 or polyorder >= window_length:
        raise ValueError("polyorder must be smaller than window_length.")
    # The filter works on a regular grid; a date without an image is an
    # empty step of that grid.
    step = _grid_step(times)
    positions = (times - times[0]) / step
    slots = np.rint(positions)
    if not np.allclose(positions, slots, rtol=0, atol=1e-6):
        raise ValueError(
            "savgol needs dates on a regular grid, such as daily images with "
            "missing days. Use method='linear' for other dates."
        )
    if slots[-1] + 1 > MAX_GRID_STEPS:
        raise ValueError(
            f"The dates span more than {MAX_GRID_STEPS:,} steps of {step:g}, the regular "
            "grid that holds them. Use method='linear' for such dates."
        )
    if int(slots[-1]) + 1 < window_length:
        raise ValueError("The series is shorter than window_length.")
    filled = _core.fill_savgol(
        flat,
        slots.astype(np.intc),
        window_length,
        polyorder,
        limit / step,
        bool(extend),
        replace == "all",
        workers,
    )
    return filled.reshape(series.shape)


def fill_gaps(
    rasters: Sequence[Any],
    dates: Sequence[Any] | None = None,
    *,
    method: str = "linear",
    limit: float | None = 5,
    extend: bool = True,
    valid_range: Sequence[float] | None = None,
    window_length: int = 7,
    polyorder: int = 2,
    replace: str = "gaps",
    output_paths: Sequence[str | os.PathLike[str]] | None = None,
    overwrite: bool = False,
    workers: int = 1,
) -> list[RasterData]:
    """Fill the gaps of an image time series, pixel by pixel through time.

    Clouds leave gaps in both the coarse and the fine images, and a fusion
    predicts only where all of its images are valid. Filling the gaps first
    makes the images more complete. Mask the filled places in the fused image
    afterwards when they should stay empty.

    Parameters
    ----------
    rasters : sequence of paths, rasterio datasets or RasterData
        The images in the order of time, on one grid.
    dates : sequence, optional
        Date of every image: calendar dates (`datetime.date`, `datetime`,
        `numpy.datetime64`, or text written as "2016-02-18", "20160218" or
        "2016-02-18T10:30:00") or numbers on a time axis, such as the day of
        the year. Without dates the images count as equally spaced.
    method : {"linear", "savgol"}
        "linear" interpolates between the nearest valid values before and
        after a gap, as `imginterp` of the ImageFusion library, which
        Yu et al. (2023) used. "savgol" fits a Savitzky-Golay filter to the
        linearly interpolated series.
    limit : float, optional
        Largest distance in time between a gap and a value that fills it, in
        days for calendar dates and in the unit of `dates` otherwise. `None`
        sets no limit.
    extend : bool
        Whether a gap with a valid value on one side only takes that value.
    valid_range : (float, float), optional
        Values outside this range count as gaps.
    window_length, polyorder : int
        Window (an odd number of time steps) and polynomial order of the
        Savitzky-Golay filter.
    replace : {"gaps", "all"}
        "gaps" keeps the valid values and fills the gaps with the filtered
        values; "all" replaces every value by the filtered one.
    output_paths : sequence of paths, optional
        GeoTIFFs to write, one per image.
    overwrite : bool
        Whether existing files may be replaced.
    workers : int
        Number of threads.
    """
    inputs = [read_raster(source) for source in rasters]
    if not inputs:
        raise ValueError("rasters must contain at least one image.")
    validate_geometry(inputs)
    if output_paths is not None and len(output_paths) != len(inputs):
        raise ValueError("output_paths must contain one path per image.")
    filled = fill_gaps_arrays(
        np.stack([raster.values for raster in inputs]),
        dates,
        method=method,
        limit=limit,
        extend=extend,
        valid_range=valid_range,
        window_length=window_length,
        polyorder=polyorder,
        replace=replace,
        workers=workers,
    )
    results = [
        RasterData(values=filled[index], profile=dict(raster.profile))
        for index, raster in enumerate(inputs)
    ]
    if output_paths is not None:
        for result, output_path in zip(results, output_paths, strict=True):
            write_raster(result, output_path, overwrite=overwrite)
    return results
