# Reference results of ImageFusion

These 9 rasters come from the R package [ImageFusion](https://github.com/JohMast/ImageFusion) (commit `cdd56a7`, 19 December 2026), which wraps the C++ library `imagefusion` of Hochschule Bochum. They let the tests compare 2 parts of this package with an established implementation:

| Test | Inputs | Reference of ImageFusion 0.0.3 |
|---|---|---|
| STARFM with one pair (`tests/test_starfm.py`) | `landsat_filled_2020068.tif`, `modis_filled_2020068.tif`, `modis_filled_2020073.tif` | `reference_starfm_2020073.tif` |
| Linear gap filling (`tests/test_gapfill.py`) | `landsat_unfilled_2020068.tif`, `_2020077.tif`, `_2020093.tif`, `_2020100.tif` | `reference_imginterp_2020077.tif` |

Each raster has 6 bands on a grid of 45 × 44 pixels near Kranj, Slovenia. The files are unchanged; only their names are shorter. `SHA256SUMS` lists their checksums.

| File here | File in ImageFusion |
|---|---|
| `landsat_filled_2020068.tif` | `inst/landsat/filled/2020068_191-28.tif_filled_kranj.tif` |
| `modis_filled_2020068.tif`, `modis_filled_2020073.tif` | `inst/modis/filled/2020068_18-04_kranj.tif`, `2020073_18-04_kranj.tif` |
| `landsat_unfilled_<date>.tif` | `inst/landsat/unfilled/<date>_<path>-<row>_kranj.tif` |
| `reference_starfm_2020073.tif` | `tests/testthat/reference/starfm_0.0.3_p73.tif` |
| `reference_imginterp_2020077.tif` | `tests/testthat/reference/imginterp_0.0.3_77.tif` |

## Licence

ImageFusion is distributed under the BSD 3-Clause licence, © 2020 Johannes Mast, Universität Würzburg. The library `imagefusion` that it wraps is © 2016–2020 Hochschule Bochum under the same licence, reproduced in [`LICENSE_imagefusion.txt`](LICENSE_imagefusion.txt). The MIT licence of this repository does not cover the files in this folder.
