# Figure scripts

**Status: Runnable.** One file per figure of Yu et al. (2023), and the supplementary Fig. S1. Each R script reads only [`source_data/`](source_data/) and writes `outputs/figNN_<name>.png`, which Git ignores. No script needs the full data record or a network connection.

```bash
Rscript scripts/figures/fig07_fused_lst_against_insitu.R       # one figure
for f in scripts/figures/fig[0-9S]*.R; do Rscript "$f"; done   # every scripted figure
```

The scripts need R 4.3 or later, and the maps also need `terra`. Text is set in Arial.

| Fig. | File | Packages | Note |
|---|---|---|---|
| 1 | `fig01_study_area.R` | `terra` | Panel (e) and the size of the legend differ from the article, see below |
| 2 | `fig02_local_bias_correction.pptx` | – | Editable PowerPoint source |
| 3 | `fig03_experimental_design.pptx` | – | Editable PowerPoint source |
| 4 | `fig04_modis_landsat_against_insitu.R` | base R | |
| 5 | `fig05_fused_lst_on_training_dates.R` | base R | |
| 6 | `fig06_spatial_examples_training_dates.R` | `terra` | |
| 7 | `fig07_fused_lst_against_insitu.R` | base R | |
| 8 | `fig08_seasonal_statistics.R` | base R | |
| 9 | `fig09_time_series.R` | base R | |
| 10 | `fig10_spatial_examples_ecostress.R` | `terra` | |
| 11 | `fig11_method_comparison.R` | base R | Draws the site statistics as they were calculated for the paper |
| 12 | `fig12_fusion_with_himawari.R` | `terra` | Preliminary test, see its [limitation](#limitation-of-fig-12) |
| S1 | `figS01_time_series_one_year.R` | base R | |

`figure_utils.R` holds the paths, colours and metrics that all figures share. `scatter_utils.R`, `map_utils.R` and `time_series_utils.R` hold the panels that several figures share.

## How the figures compare with the published versions

The scripts were rewritten in December 2026 from the original plotting code and compared with the figures of the article.

- **Figs 4, 5, 7 and 12 (a–c).** The sample numbers and statistics in the panels equal the published values.
- **Figs 8 and 11.** The boxes agree with the published figures by eye.
- **Figs 6 and 10.** The mean LST of 15 of the 16 maps agrees within 0.1 K with the original drawings. The remaining map, ECOSTRESS at Tumbarumba, agrees within 0.4 K, which reflects the coarse sampling of the comparison.
- **Fig. 1 (e).** The article shows Great Western Woodlands with shifted land cover colours: grassland appears as shrubland, shrubland as woodland, and woodland as urban. The original code stretched the colours between the lowest and the highest class of each panel, and this region has no urban land, which is the highest class. The other 11 panels have the right colours. The script here gives each class one colour in every panel.
- **Fig. 1, legend.** The legend is drawn about 1.5 times as large as in the article, so that the land cover classes can be read at the width of a page. Nothing else in the figure changed.
- **Fig. 12.** The script reproduces the figure as printed: the same records and statistics in panels (a–c), and the same maps in panels (d–l).

## Limitation of Fig. 12

Fig. 12 is a preliminary test with a geostationary sensor. It used an early version of the Himawari-8 LST, before the Himawari-ANU dataset was published ([Yu et al., 2024](https://doi.org/10.1016/j.rse.2024.114176)). The statistics may change with the published dataset and should not be used as an official benchmark.

## Source data

[`source_data/README.md`](source_data/README.md) describes each input file, its units and its origin.
