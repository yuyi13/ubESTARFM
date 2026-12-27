# What a model stores

A model is the result of training: everything that a prediction needs beside the coarse image of the target date. Training once and predicting many dates saves the search for similar pixels, which depends only on the training dates.

| Part | Content | Size for 400 × 400 pixels |
|---|---|---|
| Training images | The fine and the coarse image of each training date, as 64-bit values | 5 MB |
| Similar pixels (ubESTARFM, ESTARFM) | For every pixel, one bit per pixel of the moving window | 52 MB for a window of 51 × 51 pixels |
| Thresholds | One threshold of similarity per patch and training date | Negligible |
| Grid | Size, extent and coordinate system, which the predictions take | Negligible |
| Method and options | The method, its options, the window and the patch size | Negligible |

The weights of the similar pixels are calculated during the prediction, because they depend on which pixels of the target date are valid. A model of STARFM stores no similar pixels: its candidates depend on the target date.

The similar pixels dominate the size: 326 bytes per pixel for the default window, which gives about 330 MB for 1,000 × 1,000 pixels and 8 GB for 5,000 × 5,000 pixels. A smaller `window_radius` reduces it, and a larger image is fused tile by tile.

## Save and load

```python
import ubestarfm as ub

ub.save_model(model, "pair_20160205_20160308.npz")
model = ub.load_model("pair_20160205_20160308.npz")
```

```r
ubestarfm_save_model(model, "pair_20160205_20160308.rds")
model <- ubestarfm_load_model("pair_20160205_20160308.rds")
```

Python writes a compressed NumPy archive and R an RDS file, so a model is loaded in the language that saved it. Both give the same predictions when they are trained on the same images. A model file states the version of its format, and a file of another version is rejected with the advice to train again. The example model occupies 32 MB as a file.
