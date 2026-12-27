# The methods and their sources

The package holds 3 methods of the STARFM family and 2 ways to fill gaps. This page states what each one calculates, which source it follows, and how it was checked against that source. The code is in [`cpp/include/ubestarfm/`](../cpp/include/ubestarfm/), one header per method.

## Notation

`F` is a fine image and `C` a coarse image on the same grid. The training dates are `t1` and `t2`, and the target date is `t0`. A fusion predicts `F(t0)` from `F(t1)`, `C(t1)`, `F(t2)`, `C(t2)` and `C(t0)`. STARFM also works with one training date.

All 3 methods share 4 ideas:

1. **Similar pixels.** Within a moving window, a pixel is similar to the central pixel when their fine values differ by less than `2σ / n_classes`, where `σ` is the standard deviation of the fine image and `n_classes` an assumed number of land cover classes.
2. **Weights.** A similar pixel counts more when its fine and coarse values agree and when it lies close to the central pixel.
3. **Change.** The change of the coarse image from a training date to the target date, averaged over the similar pixels with these weights, is added to the fine value of the training date.
4. **Validity.** A pixel is predicted where every training image and the target image are valid, and only valid pixels serve as similar pixels.

| Setting | STARFM | ESTARFM | ubESTARFM |
|---|---|---|---|
| Training dates | 1 or 2 | 2 | 2 |
| `n_classes` | 40 | 4 | 2 |
| `σ` is calculated over | The whole image | Patches of 500 pixels | Patches of 200 pixels |
| Similar on | Each date separately | Both dates | Both dates |
| Conversion coefficient | None | Regression | 1 |
| Local bias correction | No | No | Yes |
| Similar pixels stored in the model | No | Yes | Yes |

## STARFM

Source: Gao et al. (2006), with the choices of the reference implementation of the United States Department of Agriculture as documented by the ImageFusion library (Hochschule Bochum; BSD 3-Clause).

For every training date `k`, a similar pixel has a spectral difference `S = |F(tk) − C(tk)|` and a temporal difference `T = |C(tk) − C(t0)|`. It is kept as a candidate when `S` or `T` is smaller than the limit of the central pixel:

```text
S_limit = min over k of ( S_centre(k) + sqrt(σ_fine² + σ_coarse²) )
T_limit = min over k of ( T_centre(k) + sqrt(2) σ_coarse )
```

`σ_fine` and `σ_coarse` are the uncertainties of the fine and of the coarse values. Each candidate has the weight `1 / ((1 + S)(1 + T) D)`, with the distance term `D = 1 + d / (w / 2)` for a distance of `d` pixels and a window of `w` pixels. A candidate whose product `(1 + S)(1 + T)` lies below the combined uncertainty has the weight 1. The prediction is the weighted mean of `F(tk) + C(t0) − C(tk)` over the candidates of all training dates. Without a candidate, it is that value of the central pixel.

| Choice | This package | Where the article differs |
|---|---|---|
| Weight | `(1 + S)(1 + T) D`, as the reference implementation | The article gives `S T D` |
| Temporal difference in the weight | With 2 training dates, as the reference implementation (`temporal_weight`) | The article always uses it |
| Candidate filter | `S` or `T` below the limit (`strict=False`) | The article requires both (`strict=True`) |
| Limit with 2 dates | The smaller one | The article takes the larger one |
| `σ` | Divided by `n`, over every pixel of the fine image that has a value | Not stated |

**Images with gaps.** ImageFusion takes `σ` over the pixels that the mask of a prediction leaves valid, so that its value can change with the target date. Here `σ` belongs to the model and covers every pixel of the fine image that has a value, so that one model serves every target date. Both rules give the same result for complete images, and their results differ where images have gaps.

**Scale.** The reference implementation was written for reflectance stored as 0 to 10,000, and the `1 +` in its weight depends on that scale. This package multiplies `S` and `T` by `10000 / (value_max − value_min)`, so that a result does not depend on the unit of the data. With `value_range=(0, 10000)` nothing is scaled. The default uncertainties are 0.5% of the width of `value_range`, which gives the 50 of the reference implementation for that range.

**Checks.** With one training date, the kernel reproduces the reference result of ImageFusion 0.0.3 for 6 bands within 3 × 10⁻⁴ on values up to 4,400 (`tests/test_starfm.py`, data in `tests/fixtures/imagefusion/`). That reference image is complete, so the check covers no gaps. For 1 and 2 dates, both filters, both weights, unequal uncertainties and images with gaps, the kernel agrees with an independent NumPy implementation at every pixel within 10⁻⁸ (`tests/oracles/starfm_oracle.py`). No reference output of another program was available for 2 training dates.

## ESTARFM

Source: Zhu et al. (2010), in the single-band branch of the IDL code that Xiaolin Zhu released on 27 July 2018.

A pixel is similar when its fine value is close to that of the central pixel on both training dates. With more than 5 similar pixels:

```text
similarity  s = 1 − ½ ( |(F1 − C1) / (F1 + C1)| + |(F2 − C2) / (F2 + C2)| )    (0.5 where s is not a number)
weight      w ∝ 1 / ( (1 − s) (1 + d / r) + 10⁻⁷ ),  normalised to a sum of 1
estimate k  P(k) = F_centre(tk) + V Σ w ( C(t0) − C(tk) )
temporal    T(k) ∝ 1 / ( | mean C(t0) − mean C(tk) | + 10⁻¹⁰ )  over the valid pixels of the window
prediction  T(1) P(1) + T(2) P(2)
```

Here `r` is the radius of the window. The conversion coefficient `V` is the slope of the regression of the fine on the coarse values of the similar pixels of both dates. It is used when the mean coarse value of the similar pixels changed by at least `min_change` between the training dates, the regression is significant (`p ≤ 0.05`, F test) and the slope lies in (0, 5]. Otherwise `V = 1`. `min_change` defaults to 2% of the upper bound of `value_range`, as in the code. A prediction at or beyond the bounds of `value_range` is replaced by the weighted mean of the fine values of the similar pixels. With 5 or fewer similar pixels, the mean change of the coarse image over the window is added to the central fine pixel.

| Choice | This package | The code of 2018 |
|---|---|---|
| Layers | One layer at a time, as the single-band branch | With several bands, a pixel is similar when it is close in every band, and the similarity is a correlation across bands |
| Moving window | Crosses the borders of the patches | Stops at the border of each block, which can leave seams |
| `σ` | Over the pixels of a patch that have a value in the fine image | Over all pixels of a block, background included |
| Option `conversion="none"` | Sets `V = 1` | Not available |

**Checks.** The kernel agrees with an independent NumPy implementation at every pixel within 10⁻⁸ (`tests/test_estarfm.py`, `tests/oracles/estarfm_oracle.py`). The scenes cover a regression that is accepted, one that is not significant, a slope above 5, a negative slope and a change below `min_change`, as well as values around 0, a constant patch and differences equal to the threshold. The reference takes the significance from SciPy; the kernel calculates it itself and agrees with SciPy within 10⁻¹⁰ (relative; `tests/test_kernel.py`). No reference output of another program was available for ESTARFM.

## ubESTARFM

Source: Yu et al. (2023) and the R code of its release ([`legacy/ubESTARFM.R`](../legacy/ubESTARFM.R)).

ubESTARFM follows ESTARFM with `V = 1` and a threshold of one standard deviation (`n_classes = 2`), and it adds the local bias correction. For each training date, the fine values of the central pixel and of its similar pixels are shifted by one value, so that their mean over the similar pixels equals the mean of the coarse values at the same places:

```text
F'(tk) = F(tk) − mean over similar pixels of F(tk) + mean over similar pixels of C(tk)
```

The shifted values replace the fine values in the similarity, in the estimate and in the replacement of an implausible prediction. The spatial detail of the fine image is kept, and its level follows the coarse image. With 5 or fewer similar pixels, the means are taken over the valid pixels of the window. The option `bias_correction=False` switches the correction off, which gives the ESTARFM baseline of the article.

| Choice | This package | The code of 2023 |
|---|---|---|
| Training and prediction | Separate, so that one model predicts many dates | One call for one date |
| Missing pixels of the target date | Left out of the similar pixels; the weights are normalised again | The same result for a complete target image |
| Similarity that is not a number | Set to 0.5, as a similarity outside [−1, 1] | Passed on, which left the pixel empty |

**Checks.** On the example images, the kernel reproduces the fused image of the 2023 release at all 159,999 valid pixels within 1.6 × 10⁻⁵ K, half a step of the 32-bit values of that file (`tests/test_legacy_golden.py`). With and without the correction, it agrees with an independent NumPy implementation at every pixel within 10⁻⁸.

## Gap filling

`fill_gaps()` works on the time series of each pixel.

- **Linear** (`method="linear"`). A gap takes the value on the straight line between the nearest valid values before and after it. A valid value further than `limit` from the gap is not used, and a value exactly `limit` away is used. With a valid value on one side only, the gap takes that value (`extend=True`) or stays empty. This is the rule of `imginterp` in the ImageFusion library, which Yu et al. (2023) used before the fusion.
- **Savitzky–Golay** (`method="savgol"`; Savitzky and Golay, 1964). The series is placed on a regular time grid, its gaps are interpolated linearly, and a polynomial of order `polyorder` is fitted to every window of `window_length` steps. At both ends of the series, the polynomial of the first and of the last window is used. A window that still holds a gap is left as it is.

**Checks.** The linear filling reproduces the reference result of ImageFusion 0.0.3 for 6 bands exactly, with the same remaining gaps (`tests/test_gapfill.py`). Each of the 402 filled pixels of that reference takes the value of one side, because the image on the other side lies beyond the limit. The interpolation between 2 values is therefore checked against `numpy.interp`. The filter agrees with `scipy.signal.savgol_filter` within 10⁻⁹.

**Dates.** Calendar dates give a time axis in days, and numbers are taken as they are. Text is read when it is written as `2016-02-18` or `20160218`, with a time as `2016-02-18T10:30:00`. Other forms are refused, and so are numbers such as 20160218, whose differences are not days.

## One kernel, 2 languages

The Python package and the R package compile the same headers. `tests/cross_language/` runs every method and both gap fillers in both languages and requires the results to agree within 10⁻⁹. It covers the example images, a gap filling on an hourly time axis, and a file of whole numbers with a scale and an offset. The result does not depend on the number of threads, because every pixel is calculated on its own.

## References

- Gao, F., Masek, J., Schwaller, M. and Hall, F., 2006. On the blending of the Landsat and MODIS surface reflectance: predicting daily Landsat surface reflectance. *IEEE Transactions on Geoscience and Remote Sensing*, *44*(8), 2207–2218. https://doi.org/10.1109/TGRS.2006.872081
- Savitzky, A. and Golay, M. J. E., 1964. Smoothing and differentiation of data by simplified least squares procedures. *Analytical Chemistry*, *36*(8), 1627–1639. https://doi.org/10.1021/ac60214a047
- Yu, Y., Renzullo, L. J., McVicar, T. R., Malone, B. P. and Tian, S., 2023. Generating daily 100 m resolution land surface temperature estimates continentally using an unbiased spatiotemporal fusion approach. *Remote Sensing of Environment*, *297*, 113784. https://doi.org/10.1016/j.rse.2023.113784
- Zhu, X., Chen, J., Gao, F., Chen, X. and Masek, J. G., 2010. An enhanced spatial and temporal adaptive reflectance fusion model for complex heterogeneous regions. *Remote Sensing of Environment*, *114*(11), 2610–2623. https://doi.org/10.1016/j.rse.2010.05.032

Codes consulted: the ESTARFM code of Xiaolin Zhu (IDL of 27 July 2018 and Python of 5 November 2021, https://xiaolinzhu.weebly.com/open-source-code.html) and the ImageFusion R package with its C++ library (https://github.com/JohMast/ImageFusion).
