#!/usr/bin/env python3
"""
Script: sync_kernel.py
Objective: Copy the C++ kernel and the example images into the R package, or check that the copies are current.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: cpp/include/ubestarfm/*.hpp and ubestarfm/data/*.tif.
Outputs: r/src/ubestarfm/*.hpp and r/inst/extdata/*.tif.
Usage: python r/sync_kernel.py [--check]
Dependencies: Python standard library.

An R package is built from its own folder, so `r/` carries a copy of the
kernel and of the example images. The originals are the files in `cpp/` and
in `ubestarfm/data/`: edit those, run this script, and commit both. The
script is left out of the built R package (`.Rbuildignore`).
"""

from __future__ import annotations

import argparse
import filecmp
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

#: (folder of the originals, pattern, folder of the copies)
COPIES = (
    (ROOT / "cpp" / "include" / "ubestarfm", "*.hpp", ROOT / "r" / "src" / "ubestarfm"),
    (ROOT / "ubestarfm" / "data", "*.tif", ROOT / "r" / "inst" / "extdata"),
)


def differences() -> list[str]:
    """Return one line for every copy that is missing, stale or without an original."""
    problems = []
    for source, pattern, target in COPIES:
        originals = {path.name: path for path in sorted(source.glob(pattern))}
        copies = {path.name: path for path in sorted(target.glob(pattern))}
        for name, path in originals.items():
            copy = copies.get(name)
            if copy is None:
                problems.append(f"missing: {target.relative_to(ROOT) / name}")
            elif not filecmp.cmp(path, copy, shallow=False):
                problems.append(f"differs: {copy.relative_to(ROOT)}")
        for name in sorted(set(copies) - set(originals)):
            problems.append(f"no original: {target.relative_to(ROOT) / name}")
    return problems


def synchronise() -> None:
    """Make every copy equal to its original and remove copies without one."""
    for source, pattern, target in COPIES:
        target.mkdir(parents=True, exist_ok=True)
        originals = {path.name for path in source.glob(pattern)}
        for path in target.glob(pattern):
            if path.name not in originals:
                path.unlink()
        for path in sorted(source.glob(pattern)):
            shutil.copy2(path, target / path.name)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    parser.add_argument(
        "--check",
        action="store_true",
        help="only report copies that differ from their originals",
    )
    arguments = parser.parse_args()
    if not arguments.check:
        synchronise()
    problems = differences()
    for line in problems:
        print(line)
    if problems:
        print("Run `python r/sync_kernel.py` and commit the result.")
        return 1
    print("The R package holds current copies of the kernel and the example images.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
