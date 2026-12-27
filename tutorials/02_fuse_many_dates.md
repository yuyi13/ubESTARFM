# Tutorial 2: Fuse many dates

The search for similar pixels depends only on the 2 training dates. Therefore, one model predicts every date between them, and it can be saved for a later session.

```bash
python tutorials/02_fuse_many_dates.py
Rscript tutorials/02_fuse_many_dates.R
```

## Step 1: Train once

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

## Step 2: Predict a batch

The example holds 3 coarse images: the 2 training dates and the date between them.

```python
targets = [images["coarse_1"], images["coarse_target"], images["coarse_2"]]
fused = ub.predict_batch(
    model,
    targets,
    value_range=(250, 350),
    output_paths=["fused_20160205.tif", "fused_20160218.tif", "fused_20160308.tif"],
    workers=4,
)
```

```r
targets <- images[c("coarse_1", "coarse_target", "coarse_2")]
fused <- ubestarfm_predict_batch(
  model, targets,
  value_range = c(250, 350),
  output_paths = c("fused_20160205.tif", "fused_20160218.tif", "fused_20160308.tif"),
  workers = 4L
)
```

`fit_predict_batch()` and `ubestarfm_fit_predict_batch()` do steps 1 and 2 in one call.

## Step 3: Save the model

```python
ub.save_model(model, "pair_20160205_20160308.npz")
model = ub.load_model("pair_20160205_20160308.npz")
```

```r
ubestarfm_save_model(model, "pair_20160205_20160308.rds")
model <- ubestarfm_load_model("pair_20160205_20160308.rds")
```

Each language has its own file format. [`docs/model-caching.md`](../docs/model-caching.md) describes what a model stores.

## Result

<p align="center">
  <img src="../docs/assets/figures/tutorial02_fuse_many_dates.png" width="80%" alt="Fused LST on 5 February, 18 February and 8 March 2016">
</p>

On a training date, the fused image is the fine image of that date after the local bias correction. Therefore, its mean follows the coarse image of each date:

| Date | Mean of the fused image (K) | Mean of the coarse image (K) |
|---|---|---|
| 5 February 2016 | 307.27 | 307.29 |
| 18 February 2016 | 311.63 | 311.62 |
| 8 March 2016 | 311.44 | 311.46 |

The 3 dates took 1.4 s with 4 threads on an Apple M3 Pro. The model occupies 57 MB in memory and 32 MB as a file; the loaded model gives the same prediction.
