# Changelog

## 3.0.1, R package only (28 December 2026)

- The R package tells R to find its compiled routines through their registered symbols only (`R_forceSymbols`), which the development version of R asks of a package in its checks for CRAN. Results are unchanged. The Python package and the kernel stay at 3.0.0.

## 3.0.0 (28 December 2026)

### Methods

- Added STARFM (Gao et al., 2006) and ESTARFM (Zhu et al., 2010) beside ubESTARFM, behind one interface (`method`). STARFM reproduces the reference result of ImageFusion 0.0.3, and each method agrees with an independent NumPy implementation at every pixel (`docs/algorithms.md`).
- Added gap filling of image time series: linear interpolation with the rule of `imginterp` (ImageFusion), and a Savitzky–Golay filter. Dates are read as date objects or as text written as `2016-02-18` or `20160218`.
- ubESTARFM reproduces the fused image of the 2023 release within 1.6 × 10⁻⁵ K, half a step of the 32-bit values of that file.
- A missing pixel of the target date is left out of the similar pixels, and the remaining weights are normalised again.
- A similarity that is not a number is set to 0.5 in ubESTARFM; the 2023 code passed it on and left the pixel empty.

### Packages

- Python is the primary package, at the repository root; the R package moved to `r/`. Both compile one C++ kernel (`cpp/`) and give the same numbers within 10⁻⁹.
- The kernel runs on threads (`workers`) and replaces the Numba code of Python and the forked processes of R.
- Training and prediction are separate: one model predicts many dates and can be saved.
- `value_range` has no default, because the packages serve variables other than land surface temperature.
- `example_data()` and `ubestarfm_example_data()` return the example images, which are installed with both packages.
- Both packages read files of whole numbers and files with a scale and an offset as their physical values, and take 2 grids as one when their corners differ by less than a tenth of a pixel.
- The R function of the 2023 release, `ubESTARFM()`, keeps working with its arguments.
- Every help page of the R package has an example, and its tests and examples run on 2 threads at most, as CRAN requires.

### Repository

- Replaced the numbered folders by descriptive paths (`docs/migration.md`).
- Added 4 tutorials in both languages (`tutorials/`), run by the tests.
- Added one script or editable slide per figure of the article, with source data, in `scripts/figures/`, and moved the processing of the article to `scripts/analysis/`.
- Preserved the published R code and its files in `legacy/`, with checksums.
- Removed the OzFlux tables; they are part of the [data record](https://doi.org/10.25919/rrpg-m948).
- Added the RECAP front page, `CITATION.cff` and `README.pdf`.
- Added workflows that test the Python package on Linux, macOS and Windows, check the R package with the settings of CRAN on the same systems and on the development version of R, compare both languages, and build the wheels.

## 2.0.0 (23 November 2023)

- The R function `ubESTARFM()` and the processing scripts of Yu et al. (2023).
