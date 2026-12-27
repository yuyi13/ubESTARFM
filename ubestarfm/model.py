"""
Script: model.py
Objective: Define the trained fusion model and the options of the three methods.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: Training images, similar-pixel masks, thresholds, spatial profile and options.
Outputs: Validated FusionModel instances.
Usage: Imported by the ubestarfm package.
Dependencies: numpy.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

SCHEMA_VERSION = 2

#: The methods of the package, from the newest to the oldest.
METHODS = ("ubestarfm", "estarfm", "starfm")

#: Options of every method with their defaults. `None` is resolved when the
#: model predicts, because it depends on the value range of the variable.
DEFAULT_OPTIONS: dict[str, dict[str, Any]] = {
    # Yu et al. (2023): the threshold of similarity is one standard deviation.
    # Without the bias correction the method is the ESTARFM baseline of that
    # article (conversion coefficient of 1).
    "ubestarfm": {"n_classes": 2.0, "bias_correction": True},
    # Zhu et al. (2010), code of 27 July 2018.
    "estarfm": {"n_classes": 4.0, "conversion": "regression", "min_change": None},
    # Gao et al. (2006), reference implementation.
    "starfm": {
        "n_classes": 40.0,
        "fine_uncertainty": None,
        "coarse_uncertainty": None,
        "strict": False,
        "temporal_weight": None,
    },
}

#: Patch side in pixels within which the threshold of similarity is
#: calculated. `None` takes the whole image as one patch.
DEFAULT_PATCH_SIZE: dict[str, int | None] = {
    "ubestarfm": 200,
    "estarfm": 500,
    "starfm": None,
}


def resolve_options(method: str, options: dict[str, Any]) -> dict[str, Any]:
    """Return the complete options of `method`, with `options` over the defaults."""
    if method not in METHODS:
        raise ValueError(f"method must be one of {', '.join(METHODS)}.")
    resolved = dict(DEFAULT_OPTIONS[method])
    unknown = sorted(set(options) - set(resolved))
    if unknown:
        raise ValueError(
            f"Unknown option for {method}: {', '.join(unknown)}. It takes {', '.join(resolved)}."
        )
    resolved.update(options)

    n_classes = float(resolved["n_classes"])
    if not np.isfinite(n_classes) or n_classes <= 0:
        raise ValueError("n_classes must be a positive number.")
    resolved["n_classes"] = n_classes
    if method == "ubestarfm":
        resolved["bias_correction"] = bool(resolved["bias_correction"])
    if method == "estarfm":
        if resolved["conversion"] not in {"regression", "none"}:
            raise ValueError("conversion must be 'regression' or 'none'.")
        if resolved["min_change"] is not None:
            resolved["min_change"] = float(resolved["min_change"])
    if method == "starfm":
        for name in ("fine_uncertainty", "coarse_uncertainty"):
            if resolved[name] is not None:
                resolved[name] = float(resolved[name])
                if not resolved[name] >= 0:
                    raise ValueError(f"{name} must not be negative.")
        resolved["strict"] = bool(resolved["strict"])
        if resolved["temporal_weight"] is not None:
            resolved["temporal_weight"] = bool(resolved["temporal_weight"])
    return resolved


@dataclass(frozen=True, slots=True)
class FusionModel:
    """Training images of one or two dates, ready to predict any target date.

    `reference_values` holds the images as (fine_1, fine_2, coarse_1,
    coarse_2), or as (fine_1, coarse_1) for STARFM with one pair.
    `candidate_masks` holds the similar pixels of every pixel, one bit per
    pixel of the moving window; STARFM searches them while it predicts and
    stores none.
    """

    schema_version: int
    package_version: str
    method: str
    options: dict[str, Any]
    reference_values: np.ndarray
    reference_valid: np.ndarray
    candidate_masks: np.ndarray
    patch_thresholds: np.ndarray
    profile: dict[str, Any]
    window_radius: int
    patch_size: int

    def __post_init__(self) -> None:
        if self.schema_version != SCHEMA_VERSION:
            raise ValueError(
                f"Unsupported model version {self.schema_version}; train the model again."
            )
        options = resolve_options(self.method, dict(self.options))
        if self.window_radius < 1 or self.patch_size < 1:
            raise ValueError("window_radius and patch_size must be positive.")

        references = np.ascontiguousarray(self.reference_values, dtype=np.float64)
        valid = np.ascontiguousarray(self.reference_valid, dtype=np.bool_)
        masks = np.ascontiguousarray(self.candidate_masks, dtype=np.uint8)
        thresholds = np.ascontiguousarray(self.patch_thresholds, dtype=np.float64)
        profile = dict(self.profile)

        if references.ndim != 3 or references.shape[0] not in (2, 4):
            raise ValueError("reference_values must have the shape (2 or 4, rows, cols).")
        pairs = references.shape[0] // 2
        if self.method != "starfm" and pairs != 2:
            raise ValueError(f"{self.method} needs two pairs of images.")
        rows, cols = references.shape[1:]
        if valid.shape != (rows, cols):
            raise ValueError("reference_valid does not match the images.")

        n_patches = -(-rows // self.patch_size) * -(-cols // self.patch_size)
        if thresholds.shape != (n_patches, pairs):
            raise ValueError("patch_thresholds do not match the patches and the pairs.")

        side = 2 * self.window_radius + 1
        mask_bytes = (side * side + 7) // 8
        expected = (0, mask_bytes) if self.method == "starfm" else (rows * cols, mask_bytes)
        if masks.shape != expected:
            raise ValueError("candidate_masks do not match the images and the window.")
        if int(profile.get("height", -1)) != rows or int(profile.get("width", -1)) != cols:
            raise ValueError("The profile does not match the images.")
        if profile.get("transform") is None or profile.get("crs") is None:
            raise ValueError("The profile must contain a transform and a CRS.")

        for array in (references, valid, masks, thresholds):
            array.setflags(write=False)
        object.__setattr__(self, "options", options)
        object.__setattr__(self, "reference_values", references)
        object.__setattr__(self, "reference_valid", valid)
        object.__setattr__(self, "candidate_masks", masks)
        object.__setattr__(self, "patch_thresholds", thresholds)
        object.__setattr__(self, "profile", profile)

    @property
    def pairs(self) -> int:
        """Number of training dates: 1 or 2."""
        return self.reference_values.shape[0] // 2

    @property
    def shape(self) -> tuple[int, int]:
        """Rows and columns of the images."""
        return self.reference_valid.shape

    @property
    def mask_bytes(self) -> int:
        """Bytes of the packed similar pixels of one pixel."""
        return self.candidate_masks.shape[1]

    @property
    def patch_ids(self) -> np.ndarray:
        """Patch of every pixel, counted from 1 row by row."""
        rows, cols = self.shape
        per_row = -(-cols // self.patch_size)
        row_patch = np.arange(rows) // self.patch_size
        col_patch = np.arange(cols) // self.patch_size
        return (row_patch[:, None] * per_row + col_patch[None, :] + 1).astype(np.int32)

    @property
    def nbytes(self) -> int:
        """Bytes of the arrays of the model."""
        return sum(
            array.nbytes
            for array in (
                self.reference_values,
                self.reference_valid,
                self.candidate_masks,
                self.patch_thresholds,
            )
        )
