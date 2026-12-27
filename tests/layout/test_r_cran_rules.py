"""
Script: test_r_cran_rules.py
Objective: Check two rules of CRAN that R CMD check leaves open: two threads at most, and an example on every help page.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-28
Last updated: 2026-12-28
Inputs: The tests and the help pages of the R package.
Outputs: Pytest assertions.
Usage: python -m pytest tests/layout/test_r_cran_rules.py -v
Dependencies: Python standard library and pytest.
"""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / "r"

# CRAN checks many packages at once on shared machines and allows each two threads.
MAX_THREADS = 2
WORKERS = re.compile(r"\bworkers\s*=\s*(\d+)")


def test_r_tests_and_examples_use_at_most_two_threads() -> None:
    paths = [
        *sorted((PACKAGE / "tests").rglob("*.R")),
        *sorted((PACKAGE / "man").glob("*.Rd")),
    ]
    assert paths

    excess = {}
    for path in paths:
        counts = [int(count) for count in WORKERS.findall(path.read_text(encoding="utf-8"))]
        if counts and max(counts) > MAX_THREADS:
            excess[str(path.relative_to(ROOT))] = max(counts)
    assert excess == {}


def test_every_help_page_has_an_example() -> None:
    pages = sorted((PACKAGE / "man").glob("*.Rd"))
    assert pages

    without = [page.name for page in pages if "\\examples{" not in page.read_text(encoding="utf-8")]
    assert without == []
