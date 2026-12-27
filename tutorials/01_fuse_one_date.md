# Tutorial 1: Fuse one date

This tutorial trains ubESTARFM on 2 dates that have a fine and a coarse image, and predicts the fine image of a date that has a coarse image only.

```bash
python tutorials/01_fuse_one_date.py
Rscript tutorials/01_fuse_one_date.R
```

## Step 1: Train

Training takes the fine and the coarse image of 2 dates. All images share one grid, and missing values are masked. For every pixel, training searches the moving window (51 × 51 pixels by default) for pixels whose fine values are close to its own on both dates, and it stores them in the model.

```python
import ubestarfm as ub

images = ub.example_data()
model = ub.train(
    images["fine_1"],
    images["fine_2"],
    images["coarse_1"],
    images["coarse_2"],
    workers=4,
)
```

```r
library(ubestarfm)

images <- ubestarfm_example_data()
model <- ubestarfm_train(
  images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
  workers = 4L
)
```

## Step 2: Predict

Prediction takes the model and the coarse image of the target date. `value_range` states the plausible range of the variable, here 250 to 350 K. A prediction at or beyond these bounds is replaced by the weighted mean of the similar fine pixels.

```python
fused = ub.predict(
    model,
    images["coarse_target"],
    value_range=(250, 350),
    output_path="fused_20160218.tif",
    workers=4,
)
```

```r
fused <- ubestarfm_predict(
  model, images$coarse_target,
  value_range = c(250, 350), output_path = "fused_20160218.tif", workers = 4L
)
```

`fused` holds the values (`fused.values` in Python, a `SpatRaster` in R), and the GeoTIFF takes the grid of the training images.

## Result

<p align="center">
  <img src="../docs/assets/figures/tutorial01_fuse_one_date.png" width="100%" alt="Landsat LST on 5 February, MODIS LST and the fused LST on 18 February, and Landsat LST on 8 March 2016">
</p>

The fused image (c) has the detail of the Landsat images (a, d) and the temperature level of the MODIS image of its date (b). The script prints these numbers:

| Quantity | Value |
|---|---|
| Size of the fused image | 400 × 400 pixels |
| Mean of the coarse image | 311.62 K |
| Mean of the fused image | 311.63 K |

Training took 0.3 s and the prediction 0.6 s with 4 threads on an Apple M3 Pro (27 December 2026).

## Your own images

- **One grid.** Resample the coarse images to the grid of the fine images before the fusion. The package checks the size, the extent and the coordinate system, and it stops when they differ.
- **Missing values.** Mask clouds as missing values. A pixel is predicted where both training dates and the target date are valid.
- **Other variables.** Set `value_range` to the range of your variable, for example `(-1, 1)` for a vegetation index or `(0, 10000)` for scaled reflectance.
- **Window and patches.** `window_radius` sets the moving window (25 gives 51 × 51 pixels). `patch_size` sets the patches within which the threshold of similarity is calculated (200 pixels for ubESTARFM).
