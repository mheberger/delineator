"""
Experiment 2, vector-only baseline (December 2026).

Delineates the same 120 gages as rerun_v3.py with delineator 3.0 in vector-only
mode (`high_res=False`): the watershed is the whole home unit catchment plus
every unit catchment upstream, with no raster split at the outlet. Comparing
these watersheds with the hybrid ones from rerun_v3.py measures the area bias
of a pure vector method on the same data, and comparing both with the USGS
reference (NLDI) shows what the raster split buys in accuracy.

Run rerun_v3.py first: this script reads its results (cacs_v3.csv) and its
watersheds to pair each gage's vector and hybrid result.

Usage (from the repository root):
    .venv\\Scripts\\python.exe "benchmarking\\Experiment 2 - check accuracy\\py\\rerun_vector.py"
"""

import time

import pandas as pd

import delineator
from delineator import DelineatorConfig, delineate
from rerun_v3 import (DATA_DIR, EXPT_DIR, GAGES_CSV, USGS_DIR, V3_DIR, WATERSHEDS, _cac,
                      _load)

VECTOR_DIR = WATERSHEDS / "delineator_v3_vector"   # written by this script
V3_CSV = EXPT_DIR / "results" / "cacs_v3.csv"
RESULTS_CSV = EXPT_DIR / "results" / "cacs_vector.csv"


def main():
    VECTOR_DIR.mkdir(exist_ok=True)
    gages = pd.read_csv(GAGES_CSV, dtype={"site_no": str})
    v3 = pd.read_csv(V3_CSV, dtype={"site_no": str}).set_index("site_no")
    config = DelineatorConfig(data_dir=DATA_DIR, auto_download=False, high_res=False,
                              rivers=False, outlets=False)

    rows = []
    for _, g in gages.iterrows():
        gid = g.site_no
        t0 = time.perf_counter()
        watershed, _, _ = delineate(g.lat, g.lon, config)
        seconds = time.perf_counter() - t0
        row = dict(site_no=gid, name=g.SiteName, da_km2=g.da_km2, seconds=round(seconds, 2),
                   usgs_km2=v3.at[gid, "usgs_km2"], v3_km2=v3.at[gid, "v3_km2"],
                   cac_v3=v3.at[gid, "cac_v3"])
        if watershed is None:
            row.update(vec_km2=float("nan"), cac_vec=0.0, cac_vec_v3=float("nan"))
            print(f"{gid}: no watershed")
        else:
            watershed.to_file(VECTOR_DIR / f"gid_{gid}.gpkg", driver="GPKG")
            vec = _load(VECTOR_DIR / f"gid_{gid}.gpkg")
            usgs = _load(USGS_DIR / f"gid_{gid}.shp")
            hybrid_path = V3_DIR / f"gid_{gid}.gpkg"
            hybrid = _load(hybrid_path) if hybrid_path.exists() else None
            row.update(vec_km2=vec.area / 1e6, cac_vec=_cac(usgs, vec),
                       cac_vec_v3=_cac(hybrid, vec) if hybrid is not None else float("nan"))
            print(f"{gid}: vector {row['vec_km2']:,.1f} km², hybrid {row['v3_km2']:,.1f} km², "
                  f"USGS {row['usgs_km2']:,.1f} km²; CAC vector {row['cac_vec']:.3f}, "
                  f"hybrid {row['cac_v3']:.3f}")
        rows.append(row)

    df = pd.DataFrame(rows)
    df["excess_vs_hybrid_km2"] = df.vec_km2 - df.v3_km2
    df["excess_vs_hybrid_pct"] = df.excess_vs_hybrid_km2 / df.v3_km2 * 100
    df["bias_vec_pct"] = (df.vec_km2 - df.usgs_km2) / df.usgs_km2 * 100
    df["bias_v3_pct"] = (df.v3_km2 - df.usgs_km2) / df.usgs_km2 * 100
    df.to_csv(RESULTS_CSV, index=False)
    print(f"\ndelineator {delineator.__version__}; results in {RESULTS_CSV}")


if __name__ == "__main__":
    main()
