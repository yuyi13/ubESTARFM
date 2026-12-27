# Published code of 2023

**Status: Legacy.** This folder keeps the R code of ubESTARFM as it was released with Yu et al. (2023), byte for byte. It is the scholarly record of the article. For new work, use the packages described on the [front page](../README.md): the function `ubESTARFM()` of the R package takes the same arguments and gives the same result on the example, within 10⁻⁴ K.

| File | What it is | Path in release [`v2.0.0`](https://github.com/yuyi13/ubESTARFM/tree/v2.0.0) |
|---|---|---|
| `ubESTARFM.R` | The algorithm: one function that fuses one target date | `0_algorithm/ubESTARFM.R` |
| `example.R` | The example that ran the function on the 5 example images | `0_algorithm/example.R` |
| `visualise.R` | The script that drew the example figure | `0_algorithm/visualise.R` |
| `visualisation.png` | The example figure: MODIS LST beside the fused LST of 18 February 2016 | `3_output/visualisation.png` |
| `README_20240112.pdf` | The front page of the repository as it stood on 12 January 2024 | `README.pdf` (revised after the release) |

The fused image that `example.R` wrote, `3_output/fused_result.tif`, is kept as [`tests/fixtures/legacy/fused_result.tif`](../tests/fixtures/legacy/fused_result.tif). The tests compare the maintained packages with it.

## Run the code as published

The scripts keep the paths of the 2023 layout (`0_algorithm/`, `1_test_data/`, `3_output/`), so they belong in a checkout of the release:

```bash
git clone --branch v2.0.0 https://github.com/yuyi13/ubESTARFM.git ubESTARFM-v2.0.0
cd ubESTARFM-v2.0.0
Rscript 0_algorithm/example.R
```

They need the R packages `raster`, `foreach` and `doParallel`, and `example.R` installs a missing one from CRAN by itself.

## Differences from the maintained packages

- The 2023 function trains and predicts in one call and for one date. The packages train once and predict many dates.
- The 2023 function wrote one temporary GeoTIFF per patch and averaged every GeoTIFF in `tmp_path`. The packages keep the patches in memory.
- Where a pixel of the target date is missing, the packages leave it out of the similar pixels and weight the remaining ones again.
- The method `'baseline'` of the 2023 function is ubESTARFM without its bias correction. In the packages it is the option `bias_correction = FALSE`; the method `"estarfm"` follows the code of Zhu et al. (2010) more closely ([`docs/algorithms.md`](../docs/algorithms.md)).

## Checksums

[`SHA256SUMS`](SHA256SUMS) lists the SHA-256 checksums of the files above and of the fused image. From the repository root, `shasum -a 256 -c legacy/SHA256SUMS` (or `sha256sum -c`) verifies them, and the tests do the same.
