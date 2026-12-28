"""
Script: test_ci.py
Objective: Check that the CI workflows cover both packages, their agreement, the wheels and the published files.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-21
Last updated: 2026-12-28
Inputs: The GitHub Actions workflow files.
Outputs: Pytest assertions.
Usage: python -m pytest tests/layout/test_ci.py -v
Dependencies: Python standard library and pytest.
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WORKFLOWS = ROOT / ".github" / "workflows"


def read(name: str) -> str:
    return (WORKFLOWS / name).read_text(encoding="utf-8")


def test_required_workflows_exist() -> None:
    for name in ("python-test.yaml", "r-check.yaml", "cross-language.yaml", "wheels.yaml"):
        assert (WORKFLOWS / name).exists(), name


def test_python_workflow_builds_tests_and_checks_the_copies() -> None:
    text = read("python-test.yaml")
    assert '"3.10"' in text and '"3.14"' in text
    assert "pip install -e" in text
    assert "ruff check" in text
    assert "r/sync_kernel.py --check" in text
    assert "pytest tests" in text
    assert "py_compile" in text


def test_r_workflow_checks_the_package_in_its_folder_and_the_published_files() -> None:
    text = read("r-check.yaml")
    # The release of R on three systems, and its development version on Linux.
    for row in (
        "{os: ubuntu-latest, r: release}",
        "{os: ubuntu-latest, r: devel, http-user-agent: release}",
        "{os: macos-latest, r: release}",
        "{os: windows-latest, r: release}",
    ):
        assert row in text, row
    assert "r-version: ${{ matrix.r }}" in text
    assert "R CMD build r" in text
    assert "R CMD check --no-manual --as-cran ubestarfm_*.tar.gz" in text
    # R CMD check ends without an error status on a warning; the workflow stops on one.
    assert "grep -E '^Status:' ubestarfm.Rcheck/00check.log" in text
    assert '""|*ERROR*|*WARNING*) exit 1' in text
    # A note does not stop the run; an annotation shows it without a sign-in to the log.
    assert text.index("- name: R CMD check") < text.index("- name: Report the notes of the check")
    notes = text.split("- name: Report the notes of the check", 1)[1].split("\n      - name:", 1)[0]
    assert "if: always()" in notes and "continue-on-error: true" in notes
    assert "(NOTE|WARNING|ERROR|INFO)$" in notes
    assert "::notice title=Notes of R CMD check::" in notes
    assert "sha256sum -c legacy/SHA256SUMS" in text
    assert '"legacy", "scripts", "tutorials", "benchmarks"' in text


def test_cross_language_workflow_installs_both_packages() -> None:
    text = read("cross-language.yaml")
    assert "R CMD INSTALL r" in text
    assert "pip install -e" in text
    assert "tests/cross_language" in text and "tests/tutorials" in text


def test_wheel_workflow_checks_every_build() -> None:
    text = read("wheels.yaml")
    assert "pypa/cibuildwheel@" in text
    assert "python -m build --sdist" in text
    assert "tests/wheel_smoke.py" in text
    project = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert "[tool.cibuildwheel]" in project
    assert "tests/wheel_smoke.py" in project


def test_wheel_workflow_publishes_by_hand_and_without_a_stored_secret() -> None:
    text = read("wheels.yaml")
    publish_jobs = text[text.index("  publish-testpypi:") :]
    # Publishing needs a run that a person starts with a destination.
    assert publish_jobs.count("github.event_name == 'workflow_dispatch'") == 2
    assert "inputs.publish == 'testpypi'" in publish_jobs
    assert "inputs.publish == 'pypi'" in publish_jobs
    # Trusted publishing: an identity token of the run, and no password or token.
    assert publish_jobs.count("id-token: write") == 2
    assert "environment: pypi" in publish_jobs
    assert "secrets." not in text and "password" not in text.replace("stored password", "")


def test_wheel_workflow_can_publish_the_checked_files_of_an_earlier_run() -> None:
    text = read("wheels.yaml")
    assert "      from_run:" in text
    # With the id of an earlier run, the two build jobs are left out.
    assert text.count("if: github.event_name != 'workflow_dispatch' || inputs.from_run == ''") == 2
    earlier = text[text.index("  earlier:") : text.index("  publish-testpypi:")]
    assert "if: github.event_name == 'workflow_dispatch' && inputs.from_run != ''" in earlier
    assert "run-id: ${{ inputs.from_run }}" in earlier
    # The kind of the run is checked before its files are fetched, and the files
    # are taken over only after the check of the files and of the commit.
    kind = earlier.index('python3 tests/release_files.py run "${RUNNER_TEMP}/run.json"\n')
    fetch = earlier.index("actions/download-artifact@")
    files = earlier.index("python3 tests/release_files.py version dist")
    commit = earlier.index(
        'python3 tests/release_files.py run "${RUNNER_TEMP}/run.json" "${commit}"'
    )
    assert kind < fetch < files < commit < earlier.index("actions/upload-artifact@")
    # The job that reads another run cannot publish.
    assert "actions: read" in earlier and "id-token" not in earlier
    publish_jobs = text[text.index("  publish-testpypi:") :]
    assert publish_jobs.count("needs: [sdist, wheels, earlier]") == 2
    assert publish_jobs.count("needs.earlier.result == 'success'") == 2
    assert (
        publish_jobs.count("needs.sdist.result == 'success' && needs.wheels.result == 'success'")
        == 2
    )
