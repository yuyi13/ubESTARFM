<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/recap/readme-banner-dark.svg">
    <img alt="ubESTARFM · Spatiotemporal fusion with local bias correction" src="docs/assets/recap/readme-banner-light.svg" width="100%">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/yuyi13"><img alt="RECAP: Algorithm" src="docs/assets/recap/recap-algorithm.svg"></a>
  <a href="https://github.com/yuyi13"><img alt="RECAP: Reproduction" src="docs/assets/recap/recap-reproduction.svg"></a>
  <a href="https://doi.org/10.1016/j.rse.2023.113784"><img alt="Article: Remote Sensing of Environment 2023" src="https://img.shields.io/badge/article-RSE%202023-FF6C00"></a>
  <a href="https://doi.org/10.25919/rrpg-m948"><img alt="Data: CSIRO Data Access Portal" src="https://img.shields.io/badge/data-CSIRO%20DAP-00A9CE"></a>
  <a href="https://doi.org/10.5281/zenodo.8017282"><img alt="Code archive: Zenodo" src="https://img.shields.io/badge/code%20archive-Zenodo-1682D4"></a>
  <br>
  <a href="https://www.python.org/"><img alt="Python: 3.10 or newer" src="https://img.shields.io/badge/python-3.10%2B-3776AB"></a>
  <a href="https://www.r-project.org/"><img alt="R: 4.3 or newer" src="https://img.shields.io/badge/R-4.3%2B-276DC3"></a>
  <a href="https://pypi.org/project/ubestarfm/"><img alt="Package: PyPI" src="https://img.shields.io/badge/package-PyPI-3775A9"></a>
  <a href="LICENSE"><img alt="Licence: MIT" src="https://img.shields.io/badge/licence-MIT-yellow"></a>
</p>

# ubESTARFM · Spatiotemporal fusion with local bias correction

ubESTARFM (unbiased ESTARFM) fuses frequent coarse satellite images with occasional fine images, so that a fine image exists for every date with a coarse image. It belongs to the STARFM family of spatiotemporal fusion methods and adds a local bias correction, so that the fused image keeps the spatial detail of the fine sensor and agrees with the coarse sensor on local average. [Yu et al. (2023)](https://doi.org/10.1016/j.rse.2023.113784) introduced the method for land surface temperature (LST), and it has since been applied to vegetation indices (Yu et al., 2026) and evapotranspiration (Guo et al., 2026).

The method is released here as a Python package and an R package, both named `ubestarfm`, which share one C++ kernel and give the same numbers. The packages also hold STARFM and ESTARFM, the 2 earlier methods of the family, and 2 ways to fill gaps in an image time series. The repository adds 4 tutorials, the scripts and data behind the figures of the article, and the R code of its 2023 release.

## Scientific background

Satellite sensors trade spatial detail against revisit time. Landsat resolves individual fields and returns every 16 days, and clouds remove many of its images, whereas MODIS observes every day at 250 m to 1 km. Spatiotemporal fusion combines both: from dense coarse images and sparse fine images, it synthesises fine images at the frequency of the coarse sensor (Zhu et al., 2018).

<p align="center">
  <img src="docs/assets/figures/spatiotemporal-fusion.jpg" width="100%" alt="Dense coarse images and sparse fine images enter a spatiotemporal fusion, which returns synthesised fine images">
  <br><em>Input and output of spatiotemporal fusion (Fig. 1 of Zhu et al., 2018).</em>
</p>

The STARFM family predicts each fine pixel from pixels that resemble it. STARFM (Gao et al., 2006) searches a moving window for similar pixels, whose fine values are close to that of the central pixel. It adds to the fine image of a training date the change of the coarse image up to the target date, averaged over the similar pixels with weights for their similarity and distance. ESTARFM (Zhu et al., 2010) trains on 2 dates and scales the change with a conversion coefficient, which serves heterogeneous landscapes. Both methods were designed for surface reflectance. For a variable such as LST, the 2 sensors can differ systematically, because they pass at different times and their retrievals differ, and a method that adds the coarse change to the fine image carries this difference into the fused image.

ubESTARFM follows ESTARFM and removes this difference locally. It trains on 2 dates that have both a fine and a coarse image, and it takes 4 steps for every fine pixel:

1. **Find similar pixels.** Within a moving window of 51 × 51 pixels, a pixel is similar when its fine value is close to that of the central pixel on both training dates.
2. **Correct the bias.** The central pixel and its similar pixels are shifted by one value, so that the mean of the similar fine pixels equals the mean of the coarse pixels at the same places. The spatial detail of the fine image is kept.
3. **Add the change.** The coarse change from each training date to the target date is averaged over the similar pixels, weighted by their similarity and distance, and added to the corrected fine value.
4. **Combine both dates.** The 2 estimates are averaged, with more weight on the training date whose coarse image is closer to that of the target date.

<p align="center">
  <img src="docs/assets/figures/local-bias-correction.png" width="750" alt="Local bias correction (Fig. 2 of the article)">
  <br><em>Local bias correction (Fig. 2 of the article).</em>
</p>

Against 11,290 tower observations at 12 OzFlux sites across Australia, the article reports these statistics for daily 100 m LST fused from MODIS and Landsat:

| Method | Bias (K) | ubRMSE (K) | R |
|---|---|---|---|
| ubESTARFM | 2.55 | 2.57 | 0.95 |
| ESTARFM | 4.73 | 3.80 | 0.92 |

[`docs/algorithms.md`](docs/algorithms.md) gives the equations of the 3 methods, the source that each one follows, and the checks against it.

## Repository map

| Path | What it holds | Status |
|---|---|---|
| [`ubestarfm/`](ubestarfm/) | The Python package, the primary interface: the 3 methods, gap filling, raster input and output, and the example images | Runnable |
| [`cpp/`](cpp/) | The C++ kernel that both packages compile: STARFM, ESTARFM, ubESTARFM and gap filling | Runnable |
| [`r/`](r/) | The R package on the same kernel, with its own copy of the kernel and of the example images | Runnable |
| [`tutorials/`](tutorials/) | 4 tutorials, each as a page, a Python script and an R script | Runnable |
| [`scripts/figures/`](scripts/figures/) | One file per figure of the article, with its source data | Runnable |
| [`scripts/analysis/`](scripts/analysis/) | The processing behind the article | Reference-only |
| [`legacy/`](legacy/) | The R code of the 2023 release, unchanged | Legacy |
| [`benchmarks/`](benchmarks/), [`tests/`](tests/) | Run times of the 3 methods; tests against the reference of each method, between the 2 languages and against the 2023 result | Runnable |
| [`docs/`](docs/) | Methods and their sources, migration and README images | Documentation |

*Runnable* means that the command completes with the files in this repository. *Reference-only* means that the code documents the method and needs archives that are not public. *Legacy* means that the code is kept as published.

## Quick start

Install the Python package from [PyPI](https://pypi.org/project/ubestarfm/), and clone the repository for the tutorials, the tests and the figure scripts:

```bash
python -m pip install ubestarfm
git clone https://github.com/yuyi13/ubESTARFM.git
cd ubESTARFM
```

Python 3.10 or later is required. PyPI holds built packages for Python 3.10 to 3.15 on Linux, macOS and Windows, which need no compiler. In the clone, `python -m pip install .` builds the package from its source, with a compiler for C++17 (the Command Line Tools for Xcode on macOS, `build-essential` on Linux, the Build Tools for Visual Studio on Windows). The package brings 5 example images of LST around Yanco, New South Wales: Landsat and MODIS on 5 February and 8 March 2016, and MODIS on 18 February 2016.

```python
import ubestarfm as ub

images = ub.example_data()
model = ub.train(
    images["fine_1"], images["fine_2"], images["coarse_1"], images["coarse_2"],
    workers=4,
)
fused = ub.predict(
    model, images["coarse_target"],
    value_range=(250, 350), output_path="fused_20160218.tif", workers=4,
)
```

`train()` searches the similar pixels of the 2 training dates, and `predict()` returns the fine image of the target date. `value_range` states the plausible range of the variable, here kelvin. On an Apple M3 Pro with 4 threads, training takes 0.3 s and the prediction 0.6 s.

<p align="center">
  <img src="docs/assets/figures/tutorial01_fuse_one_date.png" width="100%" alt="Landsat LST on 5 February, MODIS LST and the fused LST on 18 February, and Landsat LST on 8 March 2016">
  <br><em>The example: the fused image (c) has the detail of the Landsat images (a, d) and the temperature level of the MODIS image of its date (b).</em>
</p>

### In R

R 4.3 or later is required, with a compiler for C++17 ([Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows, the Command Line Tools for Xcode on macOS).

```r
install.packages("remotes")
remotes::install_github("yuyi13/ubESTARFM", subdir = "r")
```

```r
library(ubestarfm)

images <- ubestarfm_example_data()
model <- ubestarfm_train(
  images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
  workers = 4L
)
fused <- ubestarfm_predict(
  model, images$coarse_target,
  value_range = c(250, 350), output_path = "fused_20160218.tif", workers = 4L
)
```

### STARFM and ESTARFM

`method` selects one of the 3 methods of the family, each with the defaults of its source. STARFM also works with one training date.

```python
model = ub.train(
    images["fine_1"], images["fine_2"], images["coarse_1"], images["coarse_2"],
    method="estarfm",        # or "starfm"; the default is "ubestarfm"
)
```

<p align="center">
  <img src="docs/assets/figures/tutorial03_compare_methods.png" width="100%" alt="MODIS LST on 18 February 2016 and the fused LST of STARFM, ESTARFM and ubESTARFM">
  <br><em>The 3 methods on the example. The fused images of STARFM and ESTARFM are 2.1 K and 3.7 K warmer than the MODIS image on average, and that of ubESTARFM 0.01 K.</em>
</p>

On 8 March the Landsat image is 4.5 K warmer than the MODIS image. STARFM and ESTARFM carry such differences between the 2 sensors into the fused image, and ubESTARFM removes them locally. The example holds no independent observation of the target date; the statistics above come from the towers of the article.

### Fill gaps

Clouds leave gaps in both sensors, and a pixel is predicted where both training dates and the target date are valid. `fill_gaps()` fills gaps pixel by pixel through time, by linear interpolation between the nearest valid dates, as in the processing of the article, or with a Savitzky–Golay filter (Savitzky and Golay, 1964).

```python
filled = ub.fill_gaps(coarse_images, dates, method="linear", limit=8)     # or method="savgol"
```

`dates` holds the date of every image, as date objects or as text written as `2016-02-18` or `20160218`. `limit` is the largest distance in days between a gap and a value that fills it. [Tutorial 4](tutorials/04_fill_gaps.md) measures what the filling does to a fusion and when it pays.

### Your own images

- All images need one grid, so resample the coarse images to the grid of the fine images first.
- Mask clouds as missing values. Files of whole numbers, and files with a scale and an offset, are read as their physical values.
- Set `value_range` to the range of your variable, for example `(-1, 1)` for a vegetation index. ubESTARFM and ESTARFM replace a result at or beyond these bounds by a weighted mean of the similar pixels.
- One model predicts many dates (`predict_batch()`, `ubestarfm_predict_batch()`), and it can be saved for later (`save_model()`, `ubestarfm_save_model()`).
- A model of ubESTARFM or ESTARFM takes 326 bytes of memory per pixel with the default window, which is 8 GB for 5,000 × 5,000 pixels. Fuse a larger image tile by tile.

## Tutorials

Each tutorial is a page with the code in both languages, a Python script and an R script. The scripts run from the repository root with the example images, and the tests run them.

| Tutorial | What it teaches | Run |
|---|---|---|
| [1. Fuse one date](tutorials/01_fuse_one_date.md) | Train on 2 dates and predict the fine image of one target date | `python tutorials/01_fuse_one_date.py` |
| [2. Fuse many dates](tutorials/02_fuse_many_dates.md) | Train once, predict a batch of dates, save and load a model | `python tutorials/02_fuse_many_dates.py` |
| [3. Compare the methods](tutorials/03_compare_methods.md) | Run STARFM, ESTARFM and ubESTARFM on the same images, and set their options | `python tutorials/03_compare_methods.py` |
| [4. Fill gaps](tutorials/04_fill_gaps.md) | Fill a gap through time, fuse, and mask the filled place again | `python tutorials/04_fill_gaps.py` |

The R scripts carry the same names with the ending `.R`. [`tutorials/README.md`](tutorials/README.md) maps every task to its function in both languages.

## Guides

The tutorials teach a task step by step. These guides explain how the parts work and are read when a question arises:

- [Methods and their sources](docs/algorithms.md): the equations of STARFM, ESTARFM and ubESTARFM, the choices where sources differ, and the checks
- [What a model stores](docs/model-caching.md): the parts of a trained model, their size, saving and loading
- [Migration to version 3](docs/migration.md): old paths and calls, and the function `ubESTARFM()` of 2023, which still works
- [Benchmarks](benchmarks/README.md): run times and memory of the 3 methods
- [R package](r/README.md), [published code of 2023](legacy/README.md), [contributing](CONTRIBUTING.md) and [changelog](CHANGELOG.md)

## Reproduce the figures

```bash
Rscript scripts/figures/fig07_fused_lst_against_insitu.R       # one figure
for f in scripts/figures/fig[0-9S]*.R; do Rscript "$f"; done   # every scripted figure
```

Each script reads only `scripts/figures/source_data/` and writes to `scripts/figures/outputs/`. Fig. 1 (e) differs from the printed article, and Fig. 12 is a preliminary test. [`scripts/figures/README.md`](scripts/figures/README.md) explains both.

| Fig. | What it shows | File in `scripts/figures/` |
|---|---|---|
| 1 | The 12 OzFlux sites and their land cover | `fig01_study_area.R` |
| 2 | Local bias correction | `fig02_local_bias_correction.pptx` |
| 3 | Experimental design | `fig03_experimental_design.pptx` |
| 4 | MODIS and Landsat LST against in-situ LST | `fig04_modis_landsat_against_insitu.R` |
| 5 | Fused against MODIS LST on the training dates | `fig05_fused_lst_on_training_dates.R` |
| 6 | Maps on 2 training dates | `fig06_spatial_examples_training_dates.R` |
| 7 | MODIS and fused LST against in-situ LST | `fig07_fused_lst_against_insitu.R` |
| 8 | Statistics by season | `fig08_seasonal_statistics.R` |
| 9 | Time series at the 12 sites | `fig09_time_series.R` |
| 10 | Maps beside ECOSTRESS LST | `fig10_spatial_examples_ecostress.R` |
| 11 | Comparison of 5 methods | `fig11_method_comparison.R` |
| 12 | Preliminary test with Himawari-8 LST | `fig12_fusion_with_himawari.R` |
| S1 | Time series of one year | `figS01_time_series_one_year.R` |

## Workflow of the paper

<p align="center">
  <img src="docs/assets/figures/experimental-design.png" width="100%" alt="Experimental design (Fig. 3 of the article)">
  <br><em>Experimental design (Fig. 3 of the article).</em>
</p>

| Stage | Scripts in `scripts/analysis/` | What it does |
|---|---|---|
| 1 In-situ LST | `step1.1_*`, `step1.2_*` | Convert the longwave radiation of the OzFlux towers to LST |
| 2 Satellite LST | `step2.1_*` to `step2.5_*` | Prepare MODIS, Landsat 8 and ECOSTRESS LST |
| 3 Fusion | `step3.1_*` | Fill gaps, select the training pairs and fuse MODIS with Landsat LST |
| 4 Evaluation | `step4.1_*` to `step4.3_*` | Compare with the towers and with ECOSTRESS |
| 5 Figure data | `step5.1_*` | Extract the source data of the figures |

These scripts are kept as a record; [`scripts/analysis/README.md`](scripts/analysis/README.md) describes each one.

## Data and archives

| Item | Where | Licence | Status |
|---|---|---|---|
| Example images | [`ubestarfm/data/`](ubestarfm/data/) | MIT, with the code | In this repository |
| Figure source data | [`scripts/figures/source_data/`](scripts/figures/source_data/) | CC BY 4.0, as the data record | In this repository |
| Daily 100 m LST for 12 OzFlux regions, 2013–2021, with the input and in-situ LST | CSIRO Data Access Portal, [doi:10.25919/rrpg-m948](https://doi.org/10.25919/rrpg-m948) | CC BY 4.0 | Archive of record |
| Code, all versions | Zenodo, [doi:10.5281/zenodo.8017282](https://doi.org/10.5281/zenodo.8017282) | MIT | Archive of record |

## Citation

### Journal article

Please cite the article, and give the version or commit of this repository that you used:

> Yu, Y., Renzullo, L. J., McVicar, T. R., Malone, B. P. and Tian, S., 2023. Generating daily 100 m resolution land surface temperature estimates continentally using an unbiased spatiotemporal fusion approach. *Remote Sensing of Environment*, *297*, 113784. https://doi.org/10.1016/j.rse.2023.113784

```bibtex
@article{Yu2023_RSE,
  author  = {Yi Yu and Luigi J. Renzullo and Tim R. McVicar and Brendan P. Malone and Siyuan Tian},
  title   = {Generating daily 100 m resolution land surface temperature estimates continentally using an unbiased spatiotemporal fusion approach},
  journal = {Remote Sensing of Environment},
  volume  = {297},
  pages   = {113784},
  year    = {2023},
  doi     = {10.1016/j.rse.2023.113784}
}
```

Please also cite Gao et al. (2006) for STARFM and Zhu et al. (2010) for ESTARFM when you use these methods. The metadata of the software are in [`CITATION.cff`](CITATION.cff).

### Conference paper

> Yu, Y., Renzullo, L., Tian, S. and Malone, B., 2023. An unbiased spatiotemporal fusion approach to generate daily 100 m spatial resolution land surface temperature over a continental scale. *EGU General Assembly 2023*, Vienna, 24–28 April 2023, EGU23-1501. https://doi.org/10.5194/egusphere-egu23-1501

## References

- Gao, F., Masek, J., Schwaller, M. and Hall, F., 2006. On the blending of the Landsat and MODIS surface reflectance: predicting daily Landsat surface reflectance. *IEEE Transactions on Geoscience and Remote Sensing*, *44*(8), 2207–2218. https://doi.org/10.1109/TGRS.2006.872081
- Guo, A., Huang, S., Song, L., Chu, D. and Liu, D., 2026. Mapping field-scale daily evapotranspiration using unbiased spatio-temporal fusion approach over heterogeneous surface. *GIScience & Remote Sensing*, *63*(1), 2640260. https://doi.org/10.1080/15481603.2026.2640260
- Savitzky, A. and Golay, M. J. E., 1964. Smoothing and differentiation of data by simplified least squares procedures. *Analytical Chemistry*, *36*(8), 1627–1639. https://doi.org/10.1021/ac60214a047
- Yu, Y., McVicar, T. R., Van Niel, T. G., Renzullo, L. J., Tian, S., Malone, B. P., Peng, J., Filippi, P. and Bishop, T. F. A., 2026. Assessing how spatiotemporal fusion enables an agricultural drought index to represent ecosystem evaporative stress dynamics at continent-to-field scales. *ESS Open Archive*. https://doi.org/10.22541/essoar.15001424/v1
- Zhu, X., Cai, F., Tian, J. and Williams, T. K.-A., 2018. Spatiotemporal fusion of multisource remote sensing data: literature survey, taxonomy, principles, applications, and future directions. *Remote Sensing*, *10*(4), 527. https://doi.org/10.3390/rs10040527
- Zhu, X., Chen, J., Gao, F., Chen, X. and Masek, J. G., 2010. An enhanced spatial and temporal adaptive reflectance fusion model for complex heterogeneous regions. *Remote Sensing of Environment*, *114*(11), 2610–2623. https://doi.org/10.1016/j.rse.2010.05.032

## Licence

The code is released under the [MIT licence](LICENSE). The data keep the licences given above. The illustration of spatiotemporal fusion is Fig. 1 of Zhu et al. (2018), reproduced at a smaller size under the CC BY 4.0 licence of that article. The reference rasters in [`tests/fixtures/imagefusion/`](tests/fixtures/imagefusion/) come from the ImageFusion package under its BSD 3-Clause licence.
