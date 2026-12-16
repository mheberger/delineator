"""
Aggregation ablation for Experiment 3 (December 2026).

Hierarchical aggregation is the paper's main claim of novelty: instead of
dissolving every upstream unit catchment, delineator dissolves a handful of
pre-aggregated catchments from levels L1-L4 plus a fringe of unit catchments.
This script isolates that step. For each Experiment 3 outlet it times
delineate() twice, warm, with the same settings as the benchmark harness:

  hier  the package as shipped (levels L1-L4 plus unit catchments)
  l0    the hierarchy switched off: get_hierarchical_basins returns every
        upstream unit catchment as level L0, so the union is over all of them,
        as in delineator version 1

Everything else in the pipeline is identical, so the difference in time is the
cost the aggregation saves. It also compares the two watersheds (CAC and area),
which tests the claim that aggregation does not change the result.

Upstream geometries are fetched in chunks of CHUNK ids, in both modes, so the
L0 query for very large basins stays a manageable size. In hier mode every
level's list is far shorter than a chunk, so it is one query per level, as in
the package.

Usage (from the repository root):
    .venv\\Scripts\\python.exe "benchmarking\\Experiment 3 - benchmark speed, vary basin area\\aggregation_ablation.py" [--reps 3] [--ids 9 3629001]

Each mode is timed --reps times per outlet and the median kept, except that the
l0 mode for basins over --large-km2 (default 500,000 km²) is timed --large-reps
times (default 1): there each run takes minutes, so repeats add little.
"""

import argparse
import json
import statistics
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from time import perf_counter

import geopandas as gpd
import pandas as pd

import delineator
import delineator.core as core
from delineator import DelineatorConfig, delineate

HERE = Path(__file__).resolve().parent
OUTLETS = HERE / "expt3_outlets_prepared.csv"
BENCH_CONFIG = json.loads((HERE / "bench_config.json").read_text())
CHUNK = 2000
EQUAL_AREA = "EPSG:6933"  # WGS 84 / NSIDC EASE-Grid 2.0 Global (equal-area)

_state = {"mode": "hier", "n_polys": 0, "assemble_s": 0.0}
_orig_hier = core.get_hierarchical_basins
_orig_geoms = core.get_upstream_geometries
_orig_union = core._get_upstream_union


def _hier(conn, ids):
    if _state["mode"] == "l0":
        return {"L0": list(ids)}
    return _orig_hier(conn, ids)


def _geoms(db_path, basins_dict):
    out = []
    for level, comids in basins_dict.items():
        for i in range(0, len(comids), CHUNK):
            out += _orig_geoms(db_path, {level: comids[i:i + CHUNK]})
    _state["n_polys"] = len(out)
    return out


def _union(*args, **kwargs):
    t = perf_counter()
    try:
        return _orig_union(*args, **kwargs)
    finally:
        _state["assemble_s"] += perf_counter() - t


core.get_hierarchical_basins = _hier
core.get_upstream_geometries = _geoms
core._get_upstream_union = _union


def _run(lat, lng, config, mode):
    _state.update(mode=mode, n_polys=0, assemble_s=0.0)
    t = perf_counter()
    watershed, _, _ = delineate(lat, lng, config)
    total = perf_counter() - t
    if watershed is None:
        raise RuntimeError(f"delineate() returned None for ({lat}, {lng}) in {mode} mode")
    return total, _state["assemble_s"], _state["n_polys"], watershed.geometry.iloc[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=3, help="timed runs per outlet and mode (median kept)")
    ap.add_argument("--large-km2", type=float, default=500_000,
                    help="above this area, time the slow l0 mode --large-reps times instead")
    ap.add_argument("--large-reps", type=int, default=1,
                    help="l0 runs for very large basins, which take minutes each")
    ap.add_argument("--ids", type=int, nargs="*", help="only these outlet ids")
    ap.add_argument("--out", type=Path, default=HERE / "results" / f"ablation_{datetime.now():%Y-%m-%d_%H%M}.csv")
    args = ap.parse_args()

    config = DelineatorConfig(
        rivers=False, outlets=False, simplify=False, fill=False, clean=False, smooth=False,
        calc_area=False, snapping=False, cache=False, auto_download=False,
        data_dir=BENCH_CONFIG["delineator_data_dir"])

    outlets = pd.read_csv(OUTLETS)
    if args.ids:
        outlets = outlets[outlets["id"].isin(args.ids)]

    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True,
                            text=True, cwd=HERE).stdout.strip()
    print(f"delineator {delineator.__version__} (commit {commit}), {args.reps} reps, "
          f"{len(outlets)} outlets -> {args.out}", flush=True)

    rows, warmed = [], set()
    for _, o in outlets.iterrows():
        mb = int(o["megabasin"])
        if mb not in warmed:  # first delineation in a megabasin opens files; don't time it
            for mode in ("hier", "l0"):
                _run(o["lat"], o["lng"], config, mode)
            warmed.add(mb)

        res = {}
        for mode in ("hier", "l0"):
            large = o["area_delineator_km2"] > args.large_km2
            reps = args.large_reps if (mode == "l0" and large) else args.reps
            runs = [_run(o["lat"], o["lng"], config, mode) for _ in range(reps)]
            res[mode] = dict(total=statistics.median(r[0] for r in runs),
                             assemble=statistics.median(r[1] for r in runs),
                             n_polys=runs[-1][2], geom=runs[-1][3])

        g = gpd.GeoSeries([res["hier"]["geom"], res["l0"]["geom"]], crs="EPSG:4326").to_crs(EQUAL_AREA)
        a_h, a_0 = g.iloc[0].area, g.iloc[1].area
        union = g.iloc[0].union(g.iloc[1]).area
        cac = g.iloc[0].intersection(g.iloc[1]).area / union if union else float("nan")

        row = dict(id=int(o["id"]), megabasin=mb, name=o["name"],
                   area_km2=round(a_h / 1e6, 1),
                   n_polys_hier=res["hier"]["n_polys"], n_polys_l0=res["l0"]["n_polys"],
                   t_hier_s=round(res["hier"]["total"], 4), t_l0_s=round(res["l0"]["total"], 4),
                   assemble_hier_s=round(res["hier"]["assemble"], 4),
                   assemble_l0_s=round(res["l0"]["assemble"], 4),
                   speedup=round(res["l0"]["total"] / res["hier"]["total"], 2),
                   cac_hier_vs_l0=cac, area_rel_diff=(a_0 - a_h) / a_h)
        rows.append(row)
        print(f"{row['id']} mb{mb} {row['area_km2']:>12,.1f} km²: {row['n_polys_l0']:>7} unit catchments -> "
              f"{row['n_polys_hier']:>5} polygons; {row['t_hier_s']:.3f} s vs {row['t_l0_s']:.3f} s "
              f"({row['speedup']}x), CAC {cac:.9f}", flush=True)
        args.out.parent.mkdir(exist_ok=True)
        pd.DataFrame(rows).to_csv(args.out, index=False)  # rewrite as we go

    print(f"done: {len(rows)} outlets in {args.out}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
