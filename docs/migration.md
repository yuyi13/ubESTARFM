# Migration to version 3

Version 3.0.0 replaces the single R function of the 2023 release (v2.0.0) by a Python package and an R package on one C++ kernel. This page maps the old paths and calls to the new ones.

## Paths

The files of the release remain available at tag [`v2.0.0`](https://github.com/yuyi13/ubESTARFM/tree/v2.0.0).

| Path in v2.0.0 | Path in version 3 |
|---|---|
| `0_algorithm/ubESTARFM.R` | [`legacy/ubESTARFM.R`](../legacy/ubESTARFM.R), unchanged |
| `0_algorithm/example.R`, `0_algorithm/visualise.R` | [`legacy/example.R`](../legacy/example.R), [`legacy/visualise.R`](../legacy/visualise.R), unchanged |
| `1_test_data/` | [`ubestarfm/data/`](../ubestarfm/data/), with a copy in `r/inst/extdata/` |
| `2_tmp_path/` | Removed; the packages keep the patches in memory |
| `3_output/fused_result.tif` | [`tests/fixtures/legacy/fused_result.tif`](../tests/fixtures/legacy/fused_result.tif), which the tests compare with |
| `3_output/visualisation.png` | [`legacy/visualisation.png`](../legacy/visualisation.png) |
| `4_lst_processing_scripts/00_*` to `09_*` | [`scripts/analysis/`](../scripts/analysis/), renamed `step1.1_*` to `step4.3_*` |
| `4_lst_processing_scripts/10_figures.R` | One script per figure in [`scripts/figures/`](../scripts/figures/) |
| `5_ozflux_lst/` | Removed; the tables are part of the [data record](https://doi.org/10.25919/rrpg-m948) |
| `README.pdf` | [`legacy/README_20240112.pdf`](../legacy/README_20240112.pdf) |

## The R function of 2023

Scripts that call `ubESTARFM()` keep working after `source("0_algorithm/ubESTARFM.R")` is replaced by `library(ubestarfm)`: the package provides a function of that name with the same arguments. `tmp_path` is accepted and not used.

```r
remotes::install_github("yuyi13/ubESTARFM", subdir = "r")
library(ubestarfm)

ubESTARFM(
  w = 25, DN_min = 250, DN_max = 350, patch_long = 200,
  tmp_path = tempdir(), out_path = "fused.tif", method = "zero bias",
  rst_fine1, rst_fine2, rst_coarse1, rst_coarse2, rst_coarse0
)
```

New code trains once and predicts every date:

| v2.0.0 | Version 3, R | Version 3, Python |
|---|---|---|
| `ubESTARFM(...)` for each date | `ubestarfm_train()`, then `ubestarfm_predict()` | `train()`, then `predict()` |
| `w = 25` | `window_radius = 25L` | `window_radius=25` |
| `patch_long = 200` | `patch_size = 200L` | `patch_size=200` |
| `DN_min`, `DN_max` | `value_range = c(250, 350)` | `value_range=(250, 350)` |
| `method = 'zero bias'` | `method = "ubestarfm"` | `method="ubestarfm"` |
| `method = 'baseline'` | `method = "ubestarfm", bias_correction = FALSE` | `method="ubestarfm", bias_correction=False` |
| `foreach` cluster | `workers = 4L` | `workers=4` |

The method `"estarfm"` of version 3 follows the code of Zhu et al. (2010), with its conversion coefficient and its threshold, and differs from the `'baseline'` of 2023 ([`algorithms.md`](algorithms.md)).

## Development versions of 2026

The `master` branch held a development version from June to December 2026. Code written against it needs these changes:

| Development version | Version 3 |
|---|---|
| R package at the repository root, `remotes::install_github("yuyi13/ubESTARFM")` | R package in `r/`, `remotes::install_github("yuyi13/ubESTARFM", subdir = "r")` |
| Python package in `python/`, `pip install ./python` | Python package at the root: `pip install ubestarfm` from PyPI, or `pip install .` in a clone |
| `method = "zero_bias"`, `"baseline"` | `method = "ubestarfm"`, with `bias_correction = FALSE` for the baseline |
| `value_range` defaulted to 250–350 | `value_range` has no default |
| `cache = "candidates"` | Removed |
| `UBESTARFMModel` (Python) | `FusionModel` |
| `examples/`, `docs/tutorials/` | [`tutorials/`](../tutorials/) |
| Model files of that version | Train again; the format changed |
