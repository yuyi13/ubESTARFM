<!-- This page is the project description of the Python package on PyPI. -->
# ubestarfm

ubESTARFM fuses frequent coarse satellite images with occasional fine images, so that a fine image exists for every date with a coarse image. It belongs to the STARFM family and corrects the bias between the 2 sensors locally ([Yu et al., 2023](https://doi.org/10.1016/j.rse.2023.113784)). The package also provides the 2 earlier methods of the family, STARFM and ESTARFM, and 2 ways to fill gaps in an image time series.

```bash
python -m pip install ubestarfm
```

```python
import ubestarfm as ub

images = ub.example_data()   # 5 example images of land surface temperature
model = ub.train(
    images["fine_1"], images["fine_2"], images["coarse_1"], images["coarse_2"],
    workers=4,
)
fused = ub.predict(
    model, images["coarse_target"],
    value_range=(250, 350), output_path="fused.tif", workers=4,
)
```

- `method="estarfm"` and `method="starfm"` select the earlier methods.
- One model predicts many dates with `predict_batch()`, and `save_model()` keeps it for later.
- `fill_gaps()` fills gaps through time by linear interpolation or a Savitzky–Golay filter.
- All images need the same grid, and missing data must be masked. `value_range` states the plausible range of the variable.

The [repository](https://github.com/yuyi13/ubESTARFM) holds 4 [tutorials](https://github.com/yuyi13/ubESTARFM/tree/master/tutorials), a description of the [methods](https://github.com/yuyi13/ubESTARFM/blob/master/docs/algorithms.md) with the checks against their sources, an R package on the same C++ kernel, and the figures of the article. The code is released under the MIT licence.
