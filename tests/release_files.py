"""
Script: release_files.py
Objective: Check that a folder holds the complete files of one version of the Python package, and that the workflow run which built them was a complete run on the commit of the tag.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-28
Last updated: 2026-12-28
Inputs: A folder with one source distribution and its wheels; the description of a workflow run as the GitHub API returns it; the commit of the tag.
Outputs: The version, or one line, on standard output; a failed check ends with an error that names it.
Usage: python tests/release_files.py run <run.json>                      (before the files are fetched)
       python tests/release_files.py version <folder>
       python tests/release_files.py run <run.json> <commit of the tag>
Dependencies: Python standard library.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

PACKAGE = "ubestarfm"
WORKFLOW = ".github/workflows/wheels.yaml"

# A release has one wheel per Python version on each of these systems.
PLATFORMS = ("Linux x86-64", "Linux ARM64", "macOS Intel", "macOS Apple silicon", "Windows")

# In these runs the workflow builds exactly the commit that the run names.
EVENTS = ("push", "workflow_dispatch")


class ReleaseError(Exception):
    """A file or a run that does not belong to a complete release."""


def platform_of(tag: str) -> str:
    """Name the system of a wheel from its platform tag."""
    if tag == "win_amd64":
        return "Windows"
    if tag.startswith("macosx_") and tag.endswith("_arm64"):
        return "macOS Apple silicon"
    if tag.startswith("macosx_") and tag.endswith("_x86_64"):
        return "macOS Intel"
    if tag.startswith("manylinux") and tag.endswith("_aarch64"):
        return "Linux ARM64"
    if tag.startswith("manylinux") and tag.endswith("_x86_64"):
        return "Linux x86-64"
    raise ReleaseError(f"a wheel is for an unexpected system: {tag}")


def check_files(names: list[str]) -> str:
    """Return the version of the release that the file names describe."""
    if not names:
        raise ReleaseError("the run has no files of a release")
    sdists = sorted(name for name in names if name.endswith(".tar.gz"))
    wheels = sorted(name for name in names if name.endswith(".whl"))
    other = sorted(set(names) - set(sdists) - set(wheels))
    if other:
        raise ReleaseError(f"unexpected files: {', '.join(other)}")
    if len(sdists) != 1:
        raise ReleaseError(f"expected 1 source distribution, found {len(sdists)}")

    prefix = f"{PACKAGE}-"
    version = sdists[0][len(prefix) : -len(".tar.gz")]
    if not sdists[0].startswith(prefix) or not version[:1].isdigit() or "-" in version:
        raise ReleaseError(f"unexpected source distribution: {sdists[0]}")

    # The Python tag with its ABI tag, such as cp312-cp312, on every system.
    pythons: dict[str, set[tuple[str, str]]] = {platform: set() for platform in PLATFORMS}
    for name in wheels:
        # package, version, Python tag, ABI tag and platform tag.
        parts = name[: -len(".whl")].split("-")
        if len(parts) != 5 or parts[0] != PACKAGE:
            raise ReleaseError(f"unexpected wheel: {name}")
        if parts[1] != version:
            raise ReleaseError(f"{name} is not of version {version}")
        pythons[platform_of(parts[4])].add((parts[2], parts[3]))

    missing = [platform for platform in PLATFORMS if not pythons[platform]]
    if missing:
        raise ReleaseError(f"no wheels for {', '.join(missing)}")
    first = PLATFORMS[0]
    uneven = [platform for platform in PLATFORMS if pythons[platform] != pythons[first]]
    if uneven:
        raise ReleaseError(
            f"the Python versions on {', '.join(uneven)} differ from those on {first}"
        )
    return version


def check_run_kind(run: dict) -> None:
    """Accept only a complete run of the wheel workflow that built the commit it names."""
    if run.get("path") != WORKFLOW:
        raise ReleaseError(
            f"the run belongs to {run.get('path')}, and the files come from {WORKFLOW}"
        )
    if run.get("event") not in EVENTS:
        raise ReleaseError(
            f"the run was started by {run.get('event')}; accepted are {' and '.join(EVENTS)}"
        )
    if run.get("conclusion") != "success":
        raise ReleaseError(
            f"the run ended as {run.get('conclusion')}, so some files are missing or unchecked"
        )


def check_run(run: dict, tag_commit: str) -> None:
    """Accept only such a run on the commit of the tag."""
    check_run_kind(run)
    if not tag_commit or run.get("head_sha") != tag_commit:
        raise ReleaseError(
            f"the run built commit {run.get('head_sha')}, and the tag marks {tag_commit}"
        )


def main(arguments: list[str]) -> int:
    try:
        if len(arguments) == 2 and arguments[0] == "version":
            folder = Path(arguments[1])
            names = sorted(path.name for path in folder.iterdir()) if folder.is_dir() else []
            print(check_files(names))
            return 0
        if len(arguments) in (2, 3) and arguments[0] == "run":
            run = json.loads(Path(arguments[1]).read_text(encoding="utf-8"))
            if len(arguments) == 2:
                check_run_kind(run)
                print(f"Run {run.get('id')} is a complete run of {WORKFLOW}.")
            else:
                check_run(run, arguments[2].strip())
                print(f"The run built commit {arguments[2].strip()}, which the tag marks.")
            return 0
    except ReleaseError as error:
        print(f"release_files: {error}", file=sys.stderr)
        if os.environ.get("GITHUB_ACTIONS") == "true":
            # Shown on the page of the run. Standard output carries the version to the workflow.
            print(f"::error title=Files of the release::{error}", file=sys.stderr)
        return 1
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
