"""
Script: test_layout.py
Objective: Check the layout of the repository, the copies in the R package and the published files.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-28
Inputs: The files of the repository and legacy/SHA256SUMS.
Outputs: Pytest assertions.
Usage: python -m pytest tests/layout -v
Dependencies: Python standard library and pytest.
"""

from __future__ import annotations

import hashlib
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def sha256(path: Path) -> str:
    """Return the SHA-256 digest of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def test_the_three_code_folders_and_their_guides_exist() -> None:
    expected = [
        # Python package (primary), C++ kernel, R package
        "pyproject.toml",
        "setup.py",
        "ubestarfm/__init__.py",
        "ubestarfm/_core.cpp",
        "ubestarfm/data/MOD11A1_LST_cloudrm_20160218.tif",
        "cpp/include/ubestarfm/ubestarfm.hpp",
        "r/DESCRIPTION",
        "r/R/train.R",
        "r/src/kernel.cpp",
        # guides
        "README.md",
        "README.pdf",
        "CITATION.cff",
        "LICENSE",
        "docs/algorithms.md",
        "docs/migration.md",
        "docs/assets/recap/readme-banner-light.svg",
        "tutorials/README.md",
        "benchmarks/README.md",
        "legacy/README.md",
        "scripts/analysis/README.md",
        "scripts/figures/README.md",
        "scripts/figures/source_data/README.md",
    ]
    missing = [name for name in expected if not (ROOT / name).exists()]
    assert missing == []


def test_earlier_layouts_are_gone() -> None:
    former = (
        # numbered folders of the 2023 release
        "0_algorithm",
        "1_test_data",
        "2_tmp_path",
        "3_output",
        "4_lst_processing_scripts",
        "5_ozflux_lst",
        # development layout of June 2026
        "DESCRIPTION",
        "NAMESPACE",
        "man",
        "src",
        "inst",
        "python",
        "examples",
        "docs/tutorials",
        "ubestarfm/kernels.py",
    )
    assert [name for name in former if (ROOT / name).exists()] == []


def test_the_r_package_holds_current_copies() -> None:
    check = subprocess.run(
        [sys.executable, str(ROOT / "r" / "sync_kernel.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert check.returncode == 0, check.stdout


def test_versions_agree() -> None:
    version = re.search(
        r'^version = "([^"]+)"', (ROOT / "pyproject.toml").read_text(encoding="utf-8"), re.MULTILINE
    )[1]
    module = re.search(
        r'__version__ = "([^"]+)"', (ROOT / "ubestarfm" / "_version.py").read_text(encoding="utf-8")
    )[1]
    description = re.search(
        r"^Version: (\S+)", (ROOT / "r" / "DESCRIPTION").read_text(encoding="utf-8"), re.MULTILINE
    )[1]
    kernel = re.search(
        r'kKernelVersion = "([^"]+)"',
        (ROOT / "cpp" / "include" / "ubestarfm" / "common.hpp").read_text(encoding="utf-8"),
    )[1]

    assert version == module
    # Python marks a development version with .dev0 and R with .9000.
    release = version.split(".dev")[0]
    assert kernel == release
    assert version.endswith(".dev0") == description.endswith(".9000")
    # A correction of the R package alone, such as one that CRAN asks for, raises
    # its third number only: the first two stay those of the kernel.
    r_numbers = [int(part) for part in description.split(".9000")[0].split(".")]
    numbers = [int(part) for part in release.split(".")]
    assert len(r_numbers) == len(numbers) == 3
    assert r_numbers[:2] == numbers[:2]
    assert r_numbers[2] >= numbers[2]


def test_every_paper_figure_has_a_source() -> None:
    folder = ROOT / "scripts" / "figures"
    for number in range(1, 13):
        sources = [*folder.glob(f"fig{number:02d}_*.R"), *folder.glob(f"fig{number:02d}_*.pptx")]
        assert len(sources) == 1, f"Fig. {number}"


def test_figure_source_data_are_documented() -> None:
    folder = ROOT / "scripts" / "figures" / "source_data"
    guide = (folder / "README.md").read_text(encoding="utf-8")
    names = [path.name for path in folder.iterdir() if path.suffix in {".csv", ".tif"}]
    groups = [
        re.escape(name).replace(r"\{", "(").replace(r"\}", ")").replace(",", "|")
        for name in re.findall(r"`([^`\s]+\.(?:csv|tif))`", guide)
    ]
    undocumented = [n for n in names if not any(re.fullmatch(group, n) for group in groups)]
    assert undocumented == []


def test_published_files_are_preserved_byte_for_byte() -> None:
    listed = {}
    for line in (ROOT / "legacy" / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        listed[name.strip()] = digest
    assert set(listed) == {
        "legacy/ubESTARFM.R",
        "legacy/example.R",
        "legacy/visualise.R",
        "legacy/visualisation.png",
        "legacy/README_20240112.pdf",
        "tests/fixtures/legacy/fused_result.tif",
    }
    for name, digest in listed.items():
        assert sha256(ROOT / name) == digest, name
    # The algorithm and its fused image, as released in 2023.
    assert listed["legacy/ubESTARFM.R"].startswith("131f15efab127dec")
    assert listed["tests/fixtures/legacy/fused_result.tif"].startswith("c4d216842fe9624f")


def test_reference_rasters_of_imagefusion_are_unchanged() -> None:
    folder = ROOT / "tests" / "fixtures" / "imagefusion"
    for line in (folder / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        assert sha256(folder / name.strip()) == digest, name


def test_relative_links_of_the_guides_resolve() -> None:
    pages = [
        ROOT / "README.md",
        *sorted((ROOT / "docs").glob("*.md")),
        *sorted((ROOT / "tutorials").glob("*.md")),
        ROOT / "legacy" / "README.md",
        ROOT / "benchmarks" / "README.md",
        ROOT / "r" / "README.md",
        ROOT / "tests" / "cross_language" / "README.md",
        ROOT / "tests" / "fixtures" / "imagefusion" / "README.md",
    ]
    broken = []
    for page in pages:
        text = page.read_text(encoding="utf-8")
        targets = re.findall(r"\]\(([^)\s]+)\)", text) + re.findall(
            r'(?:src|srcset|href)="([^"]+)"', text
        )
        for target in targets:
            if target.startswith(("http://", "https://", "#", "mailto:")):
                continue
            path = (page.parent / target.split("#")[0]).resolve()
            if not path.exists():
                broken.append(f"{page.relative_to(ROOT)}: {target}")
    assert broken == []
