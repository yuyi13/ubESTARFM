# Tutorial 4: Fill gaps

Clouds leave gaps in the coarse and in the fine images. A fusion predicts a pixel only where both training dates and the target date are valid, so a gap in a training image stays empty on every predicted date. `fill_gaps()` fills gaps pixel by pixel through time. This tutorial cuts a gap whose true values are known out of the coarse image of the target date, fills it, fuses, and masks the filled place again.

```bash
python tutorials/04_fill_gaps.py
Rscript tutorials/04_fill_gaps.R
```

## Step 1: Fill the gap through time

The images are given in the order of time with their dates. `method="linear"` interpolates between the nearest valid values before and after a gap. This is the rule of `imginterp` in the ImageFusion library, which Yu et al. (2023) used. `limit` is the largest distance in time, here in days, between a gap and a value that fills it.

```python
import ubestarfm as ub

series = [images["coarse_1"], coarse_target_with_gap, images["coarse_2"]]
dates = ["2016-02-05", "2016-02-18", "2016-03-08"]
filled = ub.fill_gaps(series, dates, method="linear", limit=30)[1]
```

```r
series <- list(terra::rast(images$coarse_1), coarse_target_with_gap, terra::rast(images$coarse_2))
dates <- c("2016-02-05", "2016-02-18", "2016-03-08")
filled <- ubestarfm_fill_gaps(series, dates = dates, method = "linear", limit = 30)[[2]]
```

A Savitzky–Golay filter is the second method. It fits a polynomial to a moving window of the linearly interpolated series, and it suits a longer series, such as daily images:

```python
filled = ub.fill_gaps(
    daily_images, daily_dates, method="savgol", window_length=7, polyorder=2, limit=8
)
```

```r
filled <- ubestarfm_fill_gaps(daily_images, dates = daily_dates, method = "savgol", window_length = 7L, polyorder = 2L, limit = 8)
```

`replace="gaps"` (the default) keeps the valid values and fills the gaps with the filtered values, and `replace="all"` returns the filtered series. `valid_range` treats values outside a range as gaps, and `extend=False` leaves a gap empty when it has a valid value on one side only.

## Step 2: Fuse

The filled image is the target of the prediction, as in Tutorial 1.

```python
fused = ub.predict(model, filled, value_range=(250, 350))
```

```r
fused <- ubestarfm_predict(model, filled, value_range = c(250, 350))
```

## Step 3: Mask the filled place

Where the fused image should hold observed values only, the filled place is masked again with the original image.

```python
import numpy as np

gap = ~np.isfinite(coarse_target_with_gap.values)
masked = ub.read_raster(np.where(gap, np.nan, fused.values), profile=fused.profile)
```

```r
masked <- terra::mask(fused, coarse_target_with_gap)
```

## Result

<p align="center">
  <img src="../docs/assets/figures/tutorial04_fill_gaps.png" width="100%" alt="MODIS LST with a gap, the filled image, the fused image and the fused image after masking">
</p>

| Quantity | Value |
|---|---|
| Pixels in the gap | 21,965 of 160,000 |
| Filled values against the removed values | Bias −2.36 K, RMSD 2.51 K |
| Fused pixels with the gap left open, filled, and masked | 138,034, 159,999 and 138,034 |
| Fused pixels within 5 pixels of the gap, gap filled | Bias −0.99 K, RMSD 1.09 K |
| Fused pixels within 5 pixels of the gap, gap left open | Bias −0.03 K, RMSD 0.25 K |

The last 2 rows compare with the fusion of the complete coarse image. In this example the neighbours in time lie 13 and 19 days from the target date. The coarse LST rose by 4.3 K between 5 and 18 February and stayed at that level until 8 March, so a straight line between the outer dates is too low on 18 February. The filled values are 2.4 K too low, and they also lower the fused pixels beside the gap, whose moving windows reach into it.

## When to fill

- **Keep the limit short for a variable that changes fast.** Yu et al. (2023) filled daily MODIS LST with a limit of 8 days. The example images are too far apart in time for LST.
- **Fill the training images first.** A pixel that is missing in a training image is missing on every predicted date, so complete training images widen the coverage of the whole period.
- **Leave a gap of the target date open when its surroundings matter more than its coverage.** The fusion uses the valid pixels of a moving window, and the pixels beside an open gap keep their accuracy.
- **Mask the filled places** of the fused image when it should hold observed values only, as Yu et al. (2023) did.
