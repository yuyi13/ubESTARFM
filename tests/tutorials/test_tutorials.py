"""
Script: test_tutorials.py
Objective: Run every tutorial script in Python and in R, and check what it writes.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: The tutorial scripts, the example images and temporary output folders.
Outputs: Pytest assertions.
Usage: python -m pytest tests/tutorials -v
Dependencies: pytest, rasterio, ubestarfm; Rscript and the R package for the R scripts.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import rasterio

ROOT = Path(__file__).resolve().parents[2]
TUTORIALS = ROOT / "tutorials"

#: GeoTIFFs that both the Python and the R script of a tutorial write.
RASTERS = {
    "01_fuse_one_date": ["01_fused_20160218.tif"],
    "02_fuse_many_dates": [
        "02_fused_20160205.tif",
        "02_fused_20160218.tif",
        "02_fused_20160308.tif",
    ],
    "03_compare_methods": [
        "03_starfm_20160218.tif",
        "03_estarfm_20160218.tif",
        "03_ubestarfm_20160218.tif",
    ],
    "04_fill_gaps": [
        "04_filled_20160218.tif",
        "04_fused_20160218.tif",
        "04_fused_masked_20160218.tif",
    ],
}


def r_package_is_installed() -> bool:
    if shutil.which("Rscript") is None:
        return False
    check = subprocess.run(
        ["Rscript", "-e", "quit(status = !requireNamespace('ubestarfm', quietly = TRUE))"],
        capture_output=True,
        check=False,
    )
    return check.returncode == 0


def run(command: list[str], output_directory: Path) -> str:
    environment = dict(os.environ)
    # The package is imported from the repository when it is not installed.
    environment["PYTHONPATH"] = os.pathsep.join(
        [str(ROOT), environment.get("PYTHONPATH", "")]
    ).rstrip(os.pathsep)
    # Python writes UTF-8 on every system, Windows included.
    environment["PYTHONUTF8"] = "1"
    completed = subprocess.run(
        [*command, "--output-dir", str(output_directory), "--workers", "2", "--quick"],
        cwd=ROOT,
        env=environment,
        check=False,
        capture_output=True,
        encoding="utf-8",
        errors="replace",
    )
    # The end of the error output names the cause in the test report.
    assert completed.returncode == 0, completed.stderr[-2000:]
    return completed.stdout


def assert_rasters(output_directory: Path, names: list[str]) -> None:
    for name in names:
        with rasterio.open(output_directory / name) as dataset:
            assert dataset.shape == (400, 400), name
            assert dataset.crs.to_epsg() == 4326, name
            assert dataset.read(1, masked=True).count() > 100000, name


def test_every_tutorial_has_a_page_and_both_scripts() -> None:
    index = (TUTORIALS / "README.md").read_text(encoding="utf-8")
    for name in RASTERS:
        for suffix in (".md", ".py", ".R"):
            assert (TUTORIALS / f"{name}{suffix}").exists(), f"{name}{suffix}"
            assert f"({name}{suffix})" in index, f"{name}{suffix} is not in tutorials/README.md"
    pages = sorted(path.stem for path in TUTORIALS.glob("[0-9][0-9]_*.md"))
    assert pages == sorted(RASTERS)


@pytest.mark.parametrize("name", list(RASTERS))
def test_python_tutorial(name, tmp_path) -> None:
    output = run([sys.executable, str(TUTORIALS / f"{name}.py")], tmp_path)

    assert_rasters(tmp_path, RASTERS[name])
    assert output.strip()


@pytest.mark.skipif(
    not r_package_is_installed(),
    reason="Rscript with the R package ubestarfm is needed (R CMD INSTALL r).",
)
@pytest.mark.parametrize("name", list(RASTERS))
def test_r_tutorial(name, tmp_path) -> None:
    output = run(["Rscript", str(TUTORIALS / f"{name}.R")], tmp_path)

    assert_rasters(tmp_path, RASTERS[name])
    assert output.strip()


def test_the_languages_write_the_same_first_tutorial(tmp_path) -> None:
    if not r_package_is_installed():
        pytest.skip("Rscript with the R package ubestarfm is needed.")
    python_folder = tmp_path / "python"
    r_folder = tmp_path / "r"
    python_folder.mkdir()
    r_folder.mkdir()
    run([sys.executable, str(TUTORIALS / "01_fuse_one_date.py")], python_folder)
    run(["Rscript", str(TUTORIALS / "01_fuse_one_date.R")], r_folder)
    with (
        rasterio.open(python_folder / "01_fused_20160218.tif") as first,
        rasterio.open(r_folder / "01_fused_20160218.tif") as second,
    ):
        assert (first.read(1) == second.read(1)).all()
