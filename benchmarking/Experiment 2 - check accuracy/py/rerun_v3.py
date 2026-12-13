"""
Experiment 2, re-run with delineator 3.0 (December 2026).

The original delineator watersheds for this experiment were made with
version 1 (v1.0 in April 2023 for the first 100 gages, v1.3 in February 2025
for the 20 West Coast gages). Version 1's defaults differ from version 3's:
above 50,000 km² it switched to low-resolution (vector-only) mode. This script
delineates the same 120 gages with the current package and its default
settings, then compares every watershed with the USGS reference (NLDI) using
the Coefficient of Areal Correspondence (CAC), as calc_cac.py does.

Only `rivers` and `outlets` are turned off. They add extra outputs and do not
change the watershed polygon. The snapped outlet is still recorded, from the
watershed's outlet_lat/outlet_lng columns.

Usage (from the repository root):
    .venv\\Scripts\\python.exe "benchmarking\\Experiment 2 - check accuracy\\py\\rerun_v3.py"
"""

import logging
import subprocess
import time
from pathlib import Path

import geopandas as gpd
import pandas as pd
from shapely.validation import make_valid

import delineator
from delineator import DelineatorConfig, delineate

EXPT_DIR = Path(__file__).resolve().parents[1]
GAGES_CSV = EXPT_DIR / "sampling_usgs_gages" / "sample_gages.csv"
RESULTS_CSV = EXPT_DIR / "results" / "cacs_v3.csv"

# Watershed polygons live outside the repository
WATERSHEDS = Path(r"C:\Users\mheberger\Dropbox\RESEARCH\Watershed Article\benchmarking"
                  r"\Experiment 2 - check accuracy\watersheds")
USGS_DIR = WATERSHEDS / "usgs"           # NLDI reference basins
ESRI_DIR = WATERSHEDS / "esri"           # ArcGIS Online Create Watersheds
V1_DIR = WATERSHEDS / "mine"             # delineator version 1
V3_DIR = WATERSHEDS / "delineator_v3"    # written by this script

DATA_DIR = Path(r"C:\Users\mheberger\Documents\watershed_app\static\data")  # v4 data, flat layout
EQUAL_AREA_CRS = "EPSG:5070"             # CONUS Albers, as in calc_cac.py


class _Collect(logging.Handler):
    """Keep the package's warnings for the current gage."""

    def __init__(self):
        super().__init__(level=logging.WARNING)
        self.messages = []

    def emit(self, record):
        self.messages.append(record.getMessage())


def _load(path: Path):
    """Read a polygon layer, dissolve it, and repair it, in an equal-area CRS."""
    geom = gpd.read_file(path).to_crs(EQUAL_AREA_CRS).union_all()
    return geom if geom.is_valid else make_valid(geom)


def _cac(a, b) -> float:
    union = a.union(b).area
    return a.intersection(b).area / union if union > 0 else 0.0


def main():
    V3_DIR.mkdir(exist_ok=True)
    gages = pd.read_csv(GAGES_CSV, dtype={"site_no": str})
    config = DelineatorConfig(data_dir=DATA_DIR, auto_download=False,
                              rivers=False, outlets=False)

    collector = _Collect()
    logging.getLogger("delineator").addHandler(collector)

    rows = []
    for _, g in gages.iterrows():
        gid = g.site_no
        collector.messages.clear()
        t0 = time.perf_counter()
        watershed, _, _ = delineate(g.lat, g.lon, config)
        seconds = time.perf_counter() - t0

        row = dict(site_no=gid, name=g.SiteName, da_km2=g.da_km2, lat=g.lat, lon=g.lon,
                   seconds=round(seconds, 2), warnings=" | ".join(collector.messages))
        usgs = _load(USGS_DIR / f"gid_{gid}.shp")
        esri = _load(ESRI_DIR / f"gid_{gid}.shp")
        v1 = _load(V1_DIR / f"gid_{gid}.shp")
        row.update(usgs_km2=usgs.area / 1e6, esri_km2=esri.area / 1e6, v1_km2=v1.area / 1e6,
                   cac_esri=_cac(usgs, esri), cac_v1=_cac(usgs, v1))

        if watershed is None:
            row.update(v3_km2=float("nan"), cac_v3=0.0)
            print(f"{gid}: no watershed. {row['warnings']}")
        else:
            watershed.to_file(V3_DIR / f"gid_{gid}.gpkg", driver="GPKG")
            v3 = _load(V3_DIR / f"gid_{gid}.gpkg")
            row.update(v3_km2=v3.area / 1e6, cac_v3=_cac(usgs, v3),
                       outlet_lat=watershed["outlet_lat"].iloc[0],
                       outlet_lng=watershed["outlet_lng"].iloc[0])
            print(f"{gid}: {row['v3_km2']:,.1f} km² (USGS {row['usgs_km2']:,.1f}), "
                  f"CAC v3 {row['cac_v3']:.3f}, v1 {row['cac_v1']:.3f}, ESRI {row['cac_esri']:.3f}, "
                  f"{seconds:.1f} s")
        rows.append(row)

    df = pd.DataFrame(rows)
    for tool in ("v3", "v1", "esri"):
        df[f"bias_{tool}_pct"] = (df[f"{tool}_km2"] - df.usgs_km2) / df.usgs_km2 * 100
    df.to_csv(RESULTS_CSV, index=False)

    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True,
                            text=True, cwd=EXPT_DIR).stdout.strip()
    print(f"\ndelineator {delineator.__version__} (commit {commit}); results in {RESULTS_CSV}")


if __name__ == "__main__":
    main()
