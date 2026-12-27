# ubestarfm for R

The R package `ubestarfm` gives the same results as the Python package of the repository, because both compile one C++ kernel. The [front page](../README.md) describes the methods, and the [tutorials](../tutorials/) show every step in both languages.

```r
install.packages("remotes")
remotes::install_github("yuyi13/ubESTARFM", subdir = "r")
```

R 4.3 or later is required, with a compiler for C++17 ([Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows, the Command Line Tools for Xcode on macOS).

```r
library(ubestarfm)

images <- ubestarfm_example_data()
model <- ubestarfm_train(
  images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
  workers = 4L
)
fused <- ubestarfm_predict(model, images$coarse_target, value_range = c(250, 350), workers = 4L)
```

## For developers

`src/ubestarfm/` and `inst/extdata/` are copies of [`cpp/include/ubestarfm/`](../cpp/include/ubestarfm/) and [`ubestarfm/data/`](../ubestarfm/data/), so that the package builds from this folder alone. Edit the originals, then run `python r/sync_kernel.py` from the repository root; a test fails when a copy is stale.

```bash
Rscript -e 'Rcpp::compileAttributes("r")'
Rscript -e 'roxygen2::roxygenise("r")'
R CMD build r
R CMD check --no-manual --as-cran ubestarfm_*.tar.gz
```

The package keeps to the rules of CRAN: the check gives no warning, every help page has an example, and the tests and examples use two threads at most (`workers`).
