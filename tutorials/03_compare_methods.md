# Tutorial 3: Compare the methods

The package holds 3 methods of the STARFM family behind one interface: STARFM (Gao et al., 2006), ESTARFM (Zhu et al., 2010) and ubESTARFM (Yu et al., 2023). This tutorial runs them on the same images.

```bash
python tutorials/03_compare_methods.py
Rscript tutorials/03_compare_methods.R
```

## Choose a method

`method` selects the method when the model is trained. Each method keeps the defaults of its source.

```python
import ubestarfm as ub

images = ub.example_data()
fused = {}
for method in ("starfm", "estarfm", "ubestarfm"):
    model = ub.train(
        images["fine_1"],
        images["fine_2"],
        images["coarse_1"],
        images["coarse_2"],
        method=method,
        workers=4,
    )
    fused[method] = ub.predict(model, images["coarse_target"], value_range=(250, 350), workers=4)
```

```r
library(ubestarfm)

images <- ubestarfm_example_data()
fused <- list()
for (method in c("starfm", "estarfm", "ubestarfm")) {
  model <- ubestarfm_train(
    images$fine_1, images$fine_2, images$coarse_1, images$coarse_2,
    method = method, workers = 4L
  )
  fused[[method]] <- ubestarfm_predict(model, images$coarse_target, value_range = c(250, 350), workers = 4L)
}
```

STARFM also works with one training date:

```python
model = ub.train(fine_1=images["fine_1"], coarse_1=images["coarse_1"], method="starfm")
```

```r
model <- ubestarfm_train(fine_1 = images$fine_1, coarse_1 = images$coarse_1, method = "starfm")
```

## Options

Options of a method are passed to the training function by name, for example `ub.train(..., method="estarfm", n_classes=6)`. `ub.DEFAULT_OPTIONS` and `ubestarfm_options()` list them.

| Method | Option | Default | Meaning |
|---|---|---|---|
| All | `n_classes` | 2 (ubESTARFM), 4 (ESTARFM), 40 (STARFM) | A pixel is similar when its fine value differs from that of the central pixel by less than twice the standard deviation of the fine image divided by `n_classes` |
| ubESTARFM | `bias_correction` | `True` | Without it, the method is the ESTARFM baseline of Yu et al. (2023) |
| ESTARFM | `conversion` | `"regression"` | The conversion coefficient is estimated by regression; `"none"` sets it to 1 |
| ESTARFM | `min_change` | 2% of the upper bound of `value_range` | Smallest change of the coarse values between the training dates that allows the regression |
| STARFM | `fine_uncertainty`, `coarse_uncertainty` | 0.5% of the width of `value_range` | Uncertainty of the fine and of the coarse values |
| STARFM | `strict` | `False` | A candidate needs a smaller spectral and a smaller temporal difference than the central pixel; by default one of them is enough |
| STARFM | `temporal_weight` | With 2 training dates | Whether the temporal difference enters the weight |

[`docs/algorithms.md`](../docs/algorithms.md) describes each method, its source and the checks against it.

## Result

<p align="center">
  <img src="../docs/assets/figures/tutorial03_compare_methods.png" width="100%" alt="MODIS LST on 18 February 2016 and the fused LST of STARFM, ESTARFM and ubESTARFM">
</p>

| Method | Mean (K) | Mean minus coarse image (K) | Standard deviation (K) |
|---|---|---|---|
| STARFM | 313.74 | 2.12 | 2.20 |
| ESTARFM | 315.36 | 3.74 | 2.63 |
| ubESTARFM | 311.63 | 0.01 | 1.10 |

On 8 March the Landsat image is 4.5 K warmer than the MODIS image (315.97 K against 311.46 K). STARFM and ESTARFM carry such differences between the 2 sensors into the fused image, and ubESTARFM removes them locally, so its fused image follows the level of the coarse image.

The example holds no independent observation of 18 February, so the table describes how the methods differ. Their accuracy was evaluated against tower observations by Yu et al. (2023).
