# Contributing

Create changes on a feature branch, and keep the files listed in `legacy/SHA256SUMS` byte for byte unchanged.

## Where the code lives

| Part | Folder | Edit here |
|---|---|---|
| C++ kernel | `cpp/include/ubestarfm/` | Yes |
| Python package | `ubestarfm/` (`_core.cpp` binds the kernel) | Yes |
| R package | `r/` (`src/kernel.cpp` binds the kernel) | Yes, except `r/src/ubestarfm/` and `r/inst/extdata/` |

`r/src/ubestarfm/` and `r/inst/extdata/` are copies of the kernel and of the example images in `ubestarfm/data/`. After a change to the originals, run `python r/sync_kernel.py` and commit both.

## Check a change

Python, from the repository root:

```bash
python -m pip install -e ".[test]"
python -m ruff check ubestarfm tests tutorials benchmarks r/sync_kernel.py setup.py
python -m pytest tests -v
```

R:

```bash
Rscript -e 'Rcpp::compileAttributes("r")'
Rscript -e 'roxygen2::roxygenise("r")'
R CMD build r
R CMD check --no-manual --as-cran ubestarfm_*.tar.gz
```

The R package keeps to the rules of CRAN: the check gives no warning, every help page has an example, and the tests and examples use two threads at most (`workers`).

With both packages installed (`R CMD INSTALL r`), `python -m pytest tests -v` also compares R with Python and runs the R tutorials. After a change to the kernel, install both packages again, which compiles it; the tests otherwise run the kernel of the last installation.

## Release a version

1. Set the version in `pyproject.toml`, `ubestarfm/_version.py`, `r/DESCRIPTION` and, after a change to the kernel, `cpp/include/ubestarfm/common.hpp`. Give the version its date in `CHANGELOG.md`, and `version` and `date-released` in `CITATION.cff`. A correction of the R package alone, such as one that CRAN asks for, raises the third number in `r/DESCRIPTION` only and gets its own entry in `CHANGELOG.md`. It gets no `v` tag, and the next release of both packages takes a third number above both.
2. Render `README.pdf` with the version, and commit.
3. When the workflows have passed, tag the commit `v<version>` and publish the release on GitHub.
4. The workflow `Wheels` builds the source distribution and the wheels on Linux, macOS and Windows and checks each one with `tests/wheel_smoke.py`. Started by hand on the tag with the destination `pypi`, it publishes them to PyPI through trusted publishing. A version number on PyPI can be used once.
5. When GitHub does not start one of the build jobs, start the workflow by hand on the default branch with the destination and, under `from_run`, the id of an earlier complete run on the tag (the number in the address of its page). That run builds nothing: it takes the files of the earlier run, and `tests/release_files.py` accepts them only when they are complete and the earlier run built the commit of the tag.

## Conventions

- A change to a method goes with a test against its reference in `tests/oracles/` and an entry in `docs/algorithms.md` and `CHANGELOG.md`.
- A new tutorial has a page, a Python script and an R script of one name in `tutorials/`, and a row in `tutorials/README.md`.
- Every script starts with a header that names its objective, author, inputs, outputs, usage and dependencies.
- Figure scripts read only `scripts/figures/source_data/`, write only to the ignored folder `scripts/figures/outputs/`, and set text in Arial.
- After a change to `README.md` or one of its images, `README.pdf` is rendered again.
