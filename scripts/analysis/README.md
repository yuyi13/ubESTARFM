# Analysis scripts

**Status: Reference-only.** These scripts record how Yu et al. (2023) processed, fused and evaluated the land surface temperature (LST) of 12 OzFlux regions. They read archives of satellite scenes that this repository does not hold, so they cannot run elsewhere. Read them as the method. To fuse your own data, use the packages described in the [front page](../../README.md); to redraw the paper, use the [figure scripts](../figures/).

The code is that of the published release (tag [`v2.0.0`](https://github.com/yuyi13/ubESTARFM/tree/v2.0.0/4_lst_processing_scripts)) with the original paths. Only the file names and the headers are new.

| Step | Script | What it does |
|---|---|---|
| 1.1 | `step1.1_process_ozflux_rse_version.R` | Converts the longwave radiation of the towers to in-situ LST, as in the paper |
| 1.2 | `step1.2_process_ozflux_latest.R` | The updated conversion, see below |
| 2.1 | `step2.1_process_modis_lst.R` | Mosaics daytime MODIS LST and view time over Australia at 1 km |
| 2.2 | `step2.2_process_landsat_lst.py` | Calculates Landsat 8 LST with a split-window algorithm |
| 2.3 | `step2.3_mask_landsat_clouds.R` | Masks clouds and cloud shadows in Landsat LST |
| 2.4 | `step2.4_read_ecostress.R` | Converts ECOSTRESS swaths to georeferenced rasters |
| 2.5 | `step2.5_mask_ecostress_clouds.R` | Masks clouds in ECOSTRESS LST |
| 3.1 | `step3.1_fuse_modis_landsat.R` | Selects the training pairs and fuses MODIS with Landsat LST to daily 100 m |
| 4.1 | `step4.1_extract_lst_time_series.R` | Pairs the LST of every product with in-situ LST |
| 4.2 | `step4.2_evaluate_against_insitu.R` | Calculates the metrics against in-situ LST (Tables 4 to 6 of the paper) |
| 4.3 | `step4.3_evaluate_against_ecostress.R` | Calculates the pixelwise metrics against ECOSTRESS |
| 5.1 | `step5.1_extract_figure_source_data.py` | Extracts [`source_data/`](../figures/source_data/) for the figure scripts |

## Two versions of the in-situ LST

Step 1.1 is the version of the paper. It follows local daylight saving time. Step 1.2 always uses local standard time and states the time steps in seconds, which is expected to follow the satellite overpass more closely. New work should use the output of step 1.2. The [data record](https://doi.org/10.25919/rrpg-m948) holds both, in `0_FluxTower_LST/RSE_version` and `0_FluxTower_LST/latest`.

## Regenerate the figure data

Step 5.1 needs the data record (`<release>`) and the processing archive of the paper (`<archive>`), which is not public:

```bash
python scripts/analysis/step5.1_extract_figure_source_data.py \
  --release <release> --archive <archive> --out scripts/figures/source_data
```

Two runs on 24 December 2026 wrote identical files.
