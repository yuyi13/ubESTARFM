# Figure source data

These files are the inputs of the [figure scripts](../). [`step5.1_extract_figure_source_data.py`](../../analysis/step5.1_extract_figure_source_data.py) extracted them on 24 December 2026 from the [data record](https://doi.org/10.25919/rrpg-m948) (CC BY 4.0) and from the processing archive of the paper. `fig11_method_comparison.csv` was compiled by hand from the result tables of the paper.

LST is in kelvin. The LST maps cover 1° × 1° in longitude and latitude (EPSG:4326). They are stored as UInt16, where LST = value × 0.01 K and 65535 marks missing data. Empty cells in the tables are missing values.

| File | Fig. | Contents |
|---|---|---|
| `study_sites.csv` | all | The 12 OzFlux sites: `sitename`, `lat`, `lon`, `timezone` (with daylight saving), `standard_timezone`, `climate`, `landcover`, and the bounds of the region (`xmn`, `xmx`, `ymn`, `ymx`, degrees) |
| `training_dates.csv` | 5, 7–9, 12, S1 | `sitename` and `date` of the Landsat–MODIS pairs that trained the fusion |
| `fig01_land_cover.tif` | 1 | Land cover of Australia (Lymburner et al., 2015), grouped into 1 water, 2 cropland, 3 pasture, 4 grassland, 5 shrubland, 6 woodland and 7 urban; 0 is missing |
| `fig04_validation_modis_landsat.csv` | 4 | LST on the Landsat overpass dates: `sitename`, `local_time`, `in_situ`, `modis`, `landsat` |
| `fig05_fig09_validation_fused_modis.csv` | 5, 7–9, S1 | Daily LST at the towers, 2013–2021: `sitename`, `time_GMT`, `in_situ`, `modis`, `estarfm`, `ubestarfm` |
| `fig06_{calperum,samford}_{modis,landsat,estarfm,ubestarfm}_{20141110,20161129}.tif` | 6 | LST maps on two training dates |
| `fig10_{greatwesternwoodlands,tumbarumba}_{modis,ecostress,estarfm,ubestarfm}_{20190711,20200910}.tif` | 10 | LST maps on two days with an ECOSTRESS overpass |
| `fig11_method_comparison.csv` | 11 | Statistics against in-situ LST at each site: `sitename`, `method` (`estarfm`, `ubestarfm`, `ubestarfm_fine`, `long`, `tsharp`), `bias` (K), `ubrmse` (K), `r` |
| `fig12_validation_fused_himawari.csv` | 12 | LST at three towers, 2016–2021: `sitename`, `time_GMT`, `in_situ`, `himawari`, `estarfm`, `ubestarfm` (the last two from the Himawari-8 fusion; see the [limitation](../README.md#limitation-of-fig-12)) |
| `fig12_{tumbarumba,wombatstateforest,yanco}_himawari_{20181224,20191118,20200311}.tif` | 12 | LST maps of Himawari-8, early version |
| `fig12_{tumbarumba,wombatstateforest,yanco}_{estarfm,ubestarfm}_modis_{20181224,20191118,20200311}.tif` | 12 | Fused LST maps on the same days |

## Reference

Lymburner, L., Tan, P., McIntyre, A., Thankappan, M. and Sixsmith, J., 2015. Dynamic Land Cover Dataset Version 2.1. Geoscience Australia, Canberra.
