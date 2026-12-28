"""
Script: test_release_files.py
Objective: Check that the release check accepts the complete files of a run on the tag and refuses every incomplete or foreign set.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-28
Last updated: 2026-12-28
Inputs: File names and run descriptions written in this file.
Outputs: Pytest assertions.
Usage: python -m pytest tests/test_release_files.py -v
Dependencies: pytest and tests/release_files.py.
"""

from __future__ import annotations

import json

import pytest
import release_files

PYTHONS = ("cp310", "cp311", "cp312", "cp313", "cp314", "cp315")
TAGS = {
    "Linux x86-64": "manylinux_2_27_x86_64.manylinux_2_28_x86_64",
    "Linux ARM64": "manylinux_2_26_aarch64.manylinux_2_28_aarch64",
    "macOS Intel": "macosx_10_15_x86_64",
    "macOS Apple silicon": "macosx_11_0_arm64",
    "Windows": "win_amd64",
}
COMMIT = "af19c8d4e6ffde9d5eece8b8a5ec2fd519636b2f"


def wheel(python: str, tag: str, version: str = "3.0.0") -> str:
    return f"ubestarfm-{version}-{python}-{python}-{tag}.whl"


def complete(version: str = "3.0.0") -> list[str]:
    names = [f"ubestarfm-{version}.tar.gz"]
    names += [wheel(python, tag, version) for python in PYTHONS for tag in TAGS.values()]
    return names


def run(**changes: str) -> dict:
    description = {
        "path": ".github/workflows/wheels.yaml",
        "event": "push",
        "conclusion": "success",
        "head_sha": COMMIT,
    }
    description.update(changes)
    return description


def test_complete_release_gives_its_version() -> None:
    names = complete()
    assert len(names) == 31
    assert release_files.check_files(names) == "3.0.0"
    assert release_files.check_files(complete("3.1.0rc1")) == "3.1.0rc1"


def test_every_platform_tag_is_recognised() -> None:
    for platform, tag in TAGS.items():
        assert release_files.platform_of(tag) == platform
    assert release_files.platform_of("manylinux2014_x86_64.manylinux_2_17_x86_64") == "Linux x86-64"


@pytest.mark.parametrize("platform", list(TAGS))
def test_missing_system_is_refused(platform: str) -> None:
    names = [name for name in complete() if TAGS[platform] not in name]
    with pytest.raises(release_files.ReleaseError, match=platform):
        release_files.check_files(names)


def test_one_missing_wheel_is_refused() -> None:
    names = complete()
    names.remove(wheel("cp315", TAGS["Windows"]))
    with pytest.raises(release_files.ReleaseError, match="Windows"):
        release_files.check_files(names)


def test_wheel_with_another_abi_on_one_system_is_refused() -> None:
    names = [*complete(), "ubestarfm-3.0.0-cp314-cp314t-win_amd64.whl"]
    with pytest.raises(release_files.ReleaseError, match="Windows"):
        release_files.check_files(names)


def test_empty_set_is_refused() -> None:
    with pytest.raises(release_files.ReleaseError, match="no files"):
        release_files.check_files([])


def test_files_of_another_version_are_refused() -> None:
    names = complete()
    names[5] = names[5].replace("3.0.0", "3.0.1")
    with pytest.raises(release_files.ReleaseError, match="not of version 3.0.0"):
        release_files.check_files(names)


def test_source_distribution_has_to_be_single_and_of_this_package() -> None:
    with pytest.raises(release_files.ReleaseError, match="found 0"):
        release_files.check_files(complete()[1:])
    with pytest.raises(release_files.ReleaseError, match="found 2"):
        release_files.check_files([*complete(), "ubestarfm-3.0.1.tar.gz"])
    with pytest.raises(release_files.ReleaseError, match="unexpected source distribution"):
        release_files.check_files(["other-3.0.0.tar.gz", *complete()[1:]])


def test_foreign_files_are_refused() -> None:
    with pytest.raises(release_files.ReleaseError, match="unexpected files: notes.txt"):
        release_files.check_files([*complete(), "notes.txt"])
    with pytest.raises(release_files.ReleaseError, match="unexpected wheel"):
        release_files.check_files([*complete(), "other-3.0.0-cp312-cp312-win_amd64.whl"])
    with pytest.raises(release_files.ReleaseError, match="unexpected system"):
        release_files.check_files([*complete(), wheel("cp312", "musllinux_1_2_x86_64")])


def test_complete_run_on_the_commit_of_the_tag_is_accepted() -> None:
    release_files.check_run(run(), COMMIT)
    release_files.check_run(run(event="workflow_dispatch"), COMMIT)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"path": ".github/workflows/python-test.yaml"}, "belongs to"),
        ({"event": "pull_request"}, "started by pull_request"),
        ({"conclusion": "failure"}, "ended as failure"),
        ({"head_sha": "633471bdc0651aed532f48fe33ad68257881465b"}, "the tag marks"),
    ],
)
def test_other_runs_are_refused(changes: dict, message: str) -> None:
    with pytest.raises(release_files.ReleaseError, match=message):
        release_files.check_run(run(**changes), COMMIT)


def test_kind_of_run_is_checked_before_its_files_are_fetched() -> None:
    # The commit is compared later, once the version of the files is known.
    release_files.check_run_kind(run(head_sha="633471bdc0651aed532f48fe33ad68257881465b"))
    for changes in (
        {"path": ".github/workflows/r-check.yaml"},
        {"event": "pull_request"},
        {"conclusion": "cancelled"},
    ):
        with pytest.raises(release_files.ReleaseError):
            release_files.check_run_kind(run(**changes))


def test_run_without_a_tag_commit_is_refused() -> None:
    with pytest.raises(release_files.ReleaseError, match="the tag marks"):
        release_files.check_run(run(), "")


def test_command_line_reports_the_version_and_the_failures(tmp_path, capsys, monkeypatch) -> None:
    monkeypatch.delenv("GITHUB_ACTIONS", raising=False)
    folder = tmp_path / "dist"
    folder.mkdir()
    for name in complete():
        (folder / name).write_bytes(b"")
    assert release_files.main(["version", str(folder)]) == 0
    assert capsys.readouterr().out.strip() == "3.0.0"

    description = tmp_path / "run.json"
    description.write_text(json.dumps(run()), encoding="utf-8")
    assert release_files.main(["run", str(description)]) == 0
    assert "complete run" in capsys.readouterr().out
    assert release_files.main(["run", str(description), COMMIT + "\n"]) == 0
    assert COMMIT in capsys.readouterr().out

    # A run without artifacts leaves no folder behind.
    assert release_files.main(["version", str(tmp_path / "absent")]) == 1
    assert "no files" in capsys.readouterr().err

    (folder / wheel("cp312", TAGS["macOS Apple silicon"])).unlink()
    assert release_files.main(["version", str(folder)]) == 1
    captured = capsys.readouterr()
    assert captured.out == "" and "macOS Apple silicon" in captured.err

    # On GitHub the failure is also written as a note for the page of the run.
    monkeypatch.setenv("GITHUB_ACTIONS", "true")
    assert release_files.main(["version", str(folder)]) == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert (
        "::error title=Files of the release::the Python versions on macOS Apple silicon"
        in captured.err
    )

    assert release_files.main(["version"]) == 2
