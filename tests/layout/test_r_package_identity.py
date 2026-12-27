"""
Script: test_r_package_identity.py
Objective: Check that the R package is named ubestarfm and keeps the function of the 2023 release.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-27
Inputs: The metadata, sources and tests of the R package, the tutorials and the front page.
Outputs: Pytest assertions.
Usage: python -m pytest tests/layout/test_r_package_identity.py -v
Dependencies: Python standard library and pytest.
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / "r"

PACKAGE_IDENTITY_FILES = (
    "r/DESCRIPTION",
    "r/NAMESPACE",
    "r/src/RcppExports.cpp",
    "r/tests/testthat.R",
    ".github/workflows/r-check.yaml",
    "CONTRIBUTING.md",
)

PACKAGE_IDENTITY_GLOBS = (
    "r/R/*.R",
    "r/tests/testthat/*.R",
    "tutorials/*.R",
    "benchmarks/*.R",
    "tests/cross_language/*.R",
)

FORBIDDEN_PACKAGE_IDENTITIES = (
    "Package: ubESTARFM",
    "library(ubESTARFM)",
    "ubESTARFM:::",
    'package = "ubESTARFM"',
    'packageVersion("ubESTARFM")',
    'test_check("ubESTARFM")',
    "useDynLib(ubESTARFM",
    "_ubESTARFM_ubestarfm_",
    "R_init_ubESTARFM",
    "ubESTARFM_*.tar.gz",
)


def test_r_package_identity_is_lowercase() -> None:
    description = (PACKAGE / "DESCRIPTION").read_text(encoding="utf-8")
    namespace = (PACKAGE / "NAMESPACE").read_text(encoding="utf-8")

    assert description.startswith("Package: ubestarfm\n")
    assert "URL: https://github.com/yuyi13/ubESTARFM" in description
    assert "BugReports: https://github.com/yuyi13/ubESTARFM/issues" in description
    assert "useDynLib(ubestarfm, .registration = TRUE)" in namespace


def test_front_page_installs_the_r_package_from_its_folder() -> None:
    readme = (ROOT / "README.md").read_text(encoding="utf-8")

    assert 'remotes::install_github("yuyi13/ubESTARFM", subdir = "r")' in readme
    assert "library(ubestarfm)" in readme


def test_maintained_files_do_not_use_the_old_package_identity() -> None:
    stale = {}
    paths = [ROOT / relative_path for relative_path in PACKAGE_IDENTITY_FILES]
    for pattern in PACKAGE_IDENTITY_GLOBS:
        paths.extend(ROOT.glob(pattern))

    for path in sorted(set(paths)):
        text = path.read_text(encoding="utf-8")
        matches = [pattern for pattern in FORBIDDEN_PACKAGE_IDENTITIES if pattern in text]
        if matches:
            stale[str(path.relative_to(ROOT))] = matches
    assert stale == {}


def test_published_names_and_files_are_retained() -> None:
    namespace = (PACKAGE / "NAMESPACE").read_text(encoding="utf-8")
    compatibility = (PACKAGE / "R" / "compat.R").read_text(encoding="utf-8")

    assert "export(ubESTARFM)" in namespace
    assert "ubESTARFM <- function(" in compatibility
    assert (ROOT / "legacy" / "ubESTARFM.R").exists()
