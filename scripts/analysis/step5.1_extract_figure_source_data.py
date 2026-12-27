"""
Script: step5.1_extract_figure_source_data.py
Objective: Extract the small rasters and tables that the figure scripts plot from the data release and the processing archive.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-24
Last updated: 2026-12-24
Inputs: <release>, the CSIRO data collection (https://doi.org/10.25919/rrpg-m948); <archive>, the processing archive of the paper (land cover, evaluation tables, Landsat and MODIS scenes).
Outputs: Every file of scripts/figures/source_data/ except README.md and fig11_method_comparison.csv.
Usage: python scripts/analysis/step5.1_extract_figure_source_data.py --release <release> --archive <archive> --out scripts/figures/source_data
Dependencies: numpy, pandas, rasterio
"""

from __future__ import annotations

import argparse
import datetime as dt
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

NODATA = 65535

# Fig. 6: training dates at a homogeneous and a heterogeneous site.
FIG06 = {"Calperum": "2014-11-10", "Samford": "2016-11-29"}
# Fig. 10: clear-sky days with an ECOSTRESS overpass close to that of MODIS.
FIG10 = {
    "GreatWesternWoodlands": ("2019-07-11", "ECOSTRESS_LST_20190711T023821.tif"),
    "Tumbarumba": ("2020-09-10", "ECOSTRESS_LST_20200910T001439.tif"),
}
# Fig. 12: dates of the maps.
FIG12 = {"Tumbarumba": "2018-12-24", "WombatStateForest": "2019-11-18", "Yanco": "2020-03-11"}


def write_band(path: Path, array: np.ndarray, profile: dict) -> None:
    """Write one compressed band with the geometry of the source raster."""
    profile = {
        "driver": "GTiff",
        "count": 1,
        "height": array.shape[0],
        "width": array.shape[1],
        "crs": profile["crs"],
        "transform": profile["transform"],
        "dtype": array.dtype,
        "nodata": profile["nodata"],
        "compress": "deflate",
        "zlevel": 9,
        "predictor": 2,
        "tiled": False,
    }
    with rasterio.open(path, "w", **profile) as target:
        target.write(array, 1)


def extract_day(stack: Path, date: str, target: Path) -> None:
    """Copy the band of one day from a yearly stack (band 1 is 1 January)."""
    band = dt.date.fromisoformat(date).timetuple().tm_yday
    with rasterio.open(stack) as source:
        array = source.read(band)
        write_band(
            target, array, {"crs": source.crs, "transform": source.transform, "nodata": NODATA}
        )


def extract_scene(scene: Path, target: Path) -> None:
    """Copy a single-band scene."""
    with rasterio.open(scene) as source:
        write_band(
            target,
            source.read(1),
            {"crs": source.crs, "transform": source.transform, "nodata": NODATA},
        )


def extract_land_cover(archive: Path, target: Path) -> None:
    """Store the seven land cover classes (101 to 107) of Fig. 1 as 1 to 7; 0 is missing."""
    with rasterio.open(archive / "study_area.tif") as source:
        values = source.read(1).astype("float64")
        classes = np.where((values >= 101) & (values <= 107), values - 100, 0).astype("uint8")
        write_band(
            target, classes, {"crs": source.crs, "transform": source.transform, "nodata": 0}
        )


def training_dates(archive: Path, sites: pd.DataFrame) -> pd.DataFrame:
    """List the Landsat dates that trained the fusion.

    The paper kept a pair when more than two thirds of the area was clear, and
    applied this rule through the sizes of the compressed files.
    """
    rows = []
    for site in sites["sitename"]:
        for scene in sorted((archive / "0_landsat_masked" / site).glob("Landsat_LST_*.tif")):
            stamp = scene.stem[-8:]
            modis = archive / "0_terra_data" / site / f"MOD11A1_LST_daytime_{stamp}.tif"
            if scene.stat().st_size > 2.5e6 and modis.exists() and modis.stat().st_size > 1e6:
                rows.append((site, f"{stamp[:4]}-{stamp[4:6]}-{stamp[6:]}"))
    return pd.DataFrame(rows, columns=["sitename", "date"])


def evaluation_tables(archive: Path, release: Path, sites: pd.DataFrame, out: Path) -> None:
    """Join the evaluation records of the sites into one table per figure."""
    pre, fused, himawari = [], [], []
    for site in sites["sitename"]:
        table = pd.read_csv(archive / "metrics/pre_compare" / f"{site}_validation.csv").dropna()
        table.insert(0, "sitename", site)
        pre.append(table[["sitename", "local_time", "flux", "terra", "landsat_100m"]])
        table = pd.read_csv(archive / "metrics/estarfm" / f"{site}_validation.csv")
        table.insert(0, "sitename", site)
        fused.append(
            table[["sitename", "time_GMT", "flux", "terra", "estarfm_100m", "estarfm_bc_100m"]]
        )
    names = {"terra": "modis", "landsat_100m": "landsat", "flux": "in_situ"}
    names |= {"estarfm_100m": "estarfm", "estarfm_bc_100m": "ubestarfm"}
    pd.concat(pre).rename(columns=names).to_csv(out / "fig04_validation_modis_landsat.csv", index=False)
    table = pd.concat(fused).rename(columns=names)
    table = table.dropna(subset=["modis", "estarfm", "ubestarfm", "in_situ"], how="all")
    table.to_csv(out / "fig05_fig09_validation_fused_modis.csv", index=False)

    folder = release / "0_FluxTower_LST/RSE_version/validation/Himawari"
    for site in FIG12:
        table = pd.read_csv(folder / f"{site}_validation.csv")
        table.columns = ["time_GMT", "in_situ", "himawari", "estarfm", "ubestarfm"]
        table.insert(0, "sitename", site)
        himawari.append(table.dropna())
    pd.concat(himawari).to_csv(out / "fig12_validation_fused_himawari.csv", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    release, archive, out = args.release, args.archive, args.out
    out.mkdir(parents=True, exist_ok=True)

    sites = pd.read_csv(archive / "0_code/study_sites.csv").iloc[:12].sort_values("sitename")
    sites.drop(columns="tile").to_csv(out / "study_sites.csv", index=False)
    training_dates(archive, sites).to_csv(out / "training_dates.csv", index=False)
    evaluation_tables(archive, release, sites, out)
    extract_land_cover(archive, out / "fig01_land_cover.tif")

    for site, date in FIG06.items():
        stamp, year, name = date.replace("-", ""), date[:4], site.lower()
        stacks = {
            "modis": release / f"2_MODIS_LST_local/{site}/MOD11A1_LST_daytime_{year}.tif",
            "estarfm": release / f"3_ESTARFM_LST/{site}/ESTARFM_LST_daytime_{year}.tif",
            "ubestarfm": release / f"4_ubESTARFM_LST/{site}/ubESTARFM_LST_daytime_{year}.tif",
        }
        for product, stack in stacks.items():
            extract_day(stack, date, out / f"fig06_{name}_{product}_{stamp}.tif")
        scene = release / f"1_Landsat_LST/{site}/Landsat_LST_cloudrm_{stamp}.tif"
        extract_scene(scene, out / f"fig06_{name}_landsat_{stamp}.tif")

    for site, (date, scene_name) in FIG10.items():
        stamp, year, name = date.replace("-", ""), date[:4], site.lower()
        stacks = {
            "modis": release / f"2_MODIS_LST_local/{site}/MOD11A1_LST_daytime_{year}.tif",
            "estarfm": release / f"3_ESTARFM_LST/{site}/ESTARFM_LST_daytime_{year}.tif",
            "ubestarfm": release / f"4_ubESTARFM_LST/{site}/ubESTARFM_LST_daytime_{year}.tif",
        }
        for product, stack in stacks.items():
            extract_day(stack, date, out / f"fig10_{name}_{product}_{stamp}.tif")
        scene = release / f"5_ECOSTRESS_LST/{site}/{scene_name}"
        extract_scene(scene, out / f"fig10_{name}_ecostress_{stamp}.tif")

    # Fig. 12: Himawari-8 LST and the fused maps of the same dates.
    for site, date in FIG12.items():
        stamp, year, name = date.replace("-", ""), date[:4], site.lower()
        himawari = release / "6_Himawari_LST_AU_SE/6.1_Himawari_LST"
        stacks = {
            "himawari": himawari / f"{site}/Himawari_LST_daytime_{year}.tif",
            "estarfm_modis": release / f"3_ESTARFM_LST/{site}/ESTARFM_LST_daytime_{year}.tif",
            "ubestarfm_modis": release / f"4_ubESTARFM_LST/{site}/ubESTARFM_LST_daytime_{year}.tif",
        }
        for product, stack in stacks.items():
            extract_day(stack, date, out / f"fig12_{name}_{product}_{stamp}.tif")

    print(f"Wrote {len(list(out.glob('*')))} files to {out}")


if __name__ == "__main__":
    main()
