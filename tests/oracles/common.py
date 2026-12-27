"""
Script: common.py
Objective: Provide the standard deviation that both reference implementations use.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: An array of values and the delta degrees of freedom.
Outputs: The standard deviation.
Usage: Imported by estarfm_oracle.py and starfm_oracle.py.
Dependencies: numpy.
"""

from __future__ import annotations

import numpy as np


def standard_deviation(values: np.ndarray, ddof: int) -> float:
    """Standard deviation with a mean that is corrected for its rounding.

    R corrects the mean in a second pass, so that equal values give exactly 0,
    where `numpy.std` returns a tiny positive number. A threshold of exactly 0
    decides whether a constant patch has similar pixels.
    """
    if values.size <= ddof or values.size < 2:
        return np.nan
    mean = values.mean()
    mean = mean + (values - mean).mean()
    return float(np.sqrt(np.sum((values - mean) ** 2) / (values.size - ddof)))
