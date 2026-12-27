# Tutorials

Four short tutorials lead from a first fusion to a comparison of methods and to gap filling. Each one is a page with the code in Python and in R, and a script in each language that runs from the repository root with the example images of the package. The tests run every script, so the pages stay current.

| Tutorial | What it teaches | Python | R |
|---|---|---|---|
| [1. Fuse one date](01_fuse_one_date.md) | Train on 2 dates and predict the fine image of one target date | [`01_fuse_one_date.py`](01_fuse_one_date.py) | [`01_fuse_one_date.R`](01_fuse_one_date.R) |
| [2. Fuse many dates](02_fuse_many_dates.md) | Train once, predict a batch of dates, save and load a model | [`02_fuse_many_dates.py`](02_fuse_many_dates.py) | [`02_fuse_many_dates.R`](02_fuse_many_dates.R) |
| [3. Compare the methods](03_compare_methods.md) | Run STARFM, ESTARFM and ubESTARFM on the same images | [`03_compare_methods.py`](03_compare_methods.py) | [`03_compare_methods.R`](03_compare_methods.R) |
| [4. Fill gaps](04_fill_gaps.md) | Fill a gap through time, fuse, and mask the filled place again | [`04_fill_gaps.py`](04_fill_gaps.py) | [`04_fill_gaps.R`](04_fill_gaps.R) |

## Run a tutorial

Install the package of your language as the [front page](../README.md#quick-start) describes, then run a script from the repository root:

```bash
python tutorials/01_fuse_one_date.py
Rscript tutorials/01_fuse_one_date.R
```

Every script takes `--output-dir DIR` (default `tutorials/outputs/`, which Git ignores), `--workers N` (threads, default 4) and `--quick` (a window of 7 × 7 pixels, which the tests use). The Python scripts also draw the figures of these pages when `matplotlib` is installed. Both languages write the same GeoTIFFs.

## The example images

The package holds 5 images of land surface temperature (LST) in kelvin around Yanco, New South Wales (146.0–146.4° E, 34.8–35.2° S), on a grid of 400 × 400 pixels of 0.001°. `ubestarfm.example_data()` and `ubestarfm_example_data()` return their paths.

| Key | Image | Date |
|---|---|---|
| `fine_1`, `coarse_1` | Landsat 8 and MODIS (MOD11A1) LST, first training date | 5 February 2016 |
| `fine_2`, `coarse_2` | Landsat 8 and MODIS LST, second training date | 8 March 2016 |
| `coarse_target` | MODIS LST, target date | 18 February 2016 |

The MODIS images were resampled to the grid of the Landsat images, and clouds were masked.

## From task to function

| Task | Python | R |
|---|---|---|
| Train on 1 or 2 dates | `train()` | `ubestarfm_train()` |
| Predict one date | `predict()` | `ubestarfm_predict()` |
| Predict many dates | `predict_batch()` | `ubestarfm_predict_batch()` |
| Train and predict in one call | `fit_predict_batch()` | `ubestarfm_fit_predict_batch()` |
| Choose the method | `train(..., method="estarfm")` | `ubestarfm_train(..., method = "estarfm")` |
| List the options of a method | `DEFAULT_OPTIONS` | `ubestarfm_options()` |
| Save and load a model | `save_model()`, `load_model()` | `ubestarfm_save_model()`, `ubestarfm_load_model()` |
| Fill gaps in a time series | `fill_gaps()` | `ubestarfm_fill_gaps()` |
| Read and write a raster | `read_raster()`, `write_raster()` | `ubestarfm_read_raster()`, `terra::writeRaster()` |
