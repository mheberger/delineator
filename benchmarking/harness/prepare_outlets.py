"""
Pre-snap benchmark outlets to the centre of a grid cell.

The timed runs give every tool the same pixel-centre coordinate with
snapping turned off, so all three delineate exactly the same watershed and
the comparison is of delineation speed alone. (Each tool snaps differently:
delineator uses a drainage-area threshold within the home unit catchment,
and pysheds and TauDEM use a stream mask over the whole raster.)

Two ways to choose the cell (--snap):
  delineator  Snap with delineator's default threshold (25 km²), then move to
              the centre of the snapped cell. For outlets from a gauge
              catalogue, which are rarely on the right cell (Experiment 3).
  none        Use the cell the point falls in. For outlets picked from the
              flow-accumulation raster, already on the cell wanted
              (Experiment 4).

It also checks that delineator's flow-direction and accumulation rasters and
the pysheds and TauDEM flow-direction rasters named in the config share one
grid, and delineates each final outlet once with snapping off, as the
benchmark does, to record its area.

    python prepare_outlets.py SOURCE.csv OUT.csv --config bench_config.json [--snap none] [--ids ...]

SOURCE.csv needs id, lat, lng and a megabasin column (megabasin or basin).
name and area columns are copied when present. Run it once, before
run_bench.py.
"""

import argparse
import csv
import json
import math
from pathlib import Path

import rasterio
from rasterio.windows import Window

from delineator import DelineatorConfig, delineate


def read_source(path: Path, ids) -> list[dict]:
    rows = list(csv.DictReader(path.open(newline="", encoding="utf-8-sig")))
    mb_col = next((c for c in ("megabasin", "basin") if c in rows[0]), None)
    if mb_col is None:
        raise SystemExit(f"{path} needs a megabasin or basin column")
    if ids:
        wanted = set(ids)
        rows = [r for r in rows if int(r["id"]) in wanted]
        missing = wanted - {int(r["id"]) for r in rows}
        if missing:
            raise SystemExit(f"ids not in {path.name}: {sorted(missing)}")
    return [{**r, "megabasin": int(r[mb_col])} for r in rows]


def check_grids(cfg: dict, data_dir: Path, megabasins) -> None:
    for mb in megabasins:
        paths = [data_dir / f"flowdir{mb}.tif", data_dir / f"accum{mb}.tif",
                 Path(cfg["pysheds_fdir"].format(mb=mb)), Path(cfg["taudem_fdir"].format(mb=mb))]
        grids = []
        for p in paths:
            with rasterio.open(p) as src:
                grids.append((src.transform, src.shape))
        for p, (transform, shape) in zip(paths[1:], grids[1:]):
            if shape != grids[0][1] or not transform.almost_equals(grids[0][0]):
                raise SystemExit(f"{p} is not on the same grid as {paths[0]}")
    print(f"Rasters share one grid in all {len(megabasins)} megabasins")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("source", type=Path, help="CSV of requested outlets")
    parser.add_argument("out", type=Path, help="CSV to write")
    parser.add_argument("--config", type=Path, required=True, help="bench_config.json")
    parser.add_argument("--snap", choices=["delineator", "none"], default="delineator")
    parser.add_argument("--ids", nargs="+", type=int, help="only these outlet ids")
    args = parser.parse_args()

    cfg = json.loads(args.config.read_text())
    data_dir = Path(cfg["delineator_data_dir"])
    rows = read_source(args.source, args.ids)
    check_grids(cfg, data_dir, sorted({r["megabasin"] for r in rows}))

    common = dict(rivers=False, outlets=False, simplify=False, fill=False, clean=False, smooth=False,
                  auto_download=False, data_dir=str(data_dir))
    snap_config = DelineatorConfig(**common)  # delineator's default snapping
    bench_config = DelineatorConfig(**common, snapping=False)

    out = []
    for r in rows:
        oid, mb = int(r["id"]), r["megabasin"]
        lat, lng = float(r["lat"]), float(r["lng"])
        if args.snap == "delineator":
            watershed, _, _ = delineate(lat, lng, snap_config)
            if watershed is None:
                raise SystemExit(f"Could not delineate outlet {oid}")
            lat, lng = float(watershed["outlet_lat"].iloc[0]), float(watershed["outlet_lng"].iloc[0])
        with rasterio.open(data_dir / f"flowdir{mb}.tif") as src:
            col_f, row_f = ~src.transform * (lng, lat)
            col, row = math.floor(col_f), math.floor(row_f)
            lng, lat = src.transform * (col + 0.5, row + 0.5)
        with rasterio.open(data_dir / f"accum{mb}.tif") as src:
            accum = int(src.read(1, window=Window(col, row, 1, 1))[0, 0])
        watershed, _, _ = delineate(lat, lng, bench_config)
        if watershed is None:
            raise SystemExit(f"Could not delineate outlet {oid} from the cell centre ({lat}, {lng})")
        out.append({
            "id": oid, "megabasin": mb, "name": r.get("name", ""),
            "area_reported_km2": r.get("area", ""),
            "lat_requested": r["lat"], "lng_requested": r["lng"], "snap": args.snap,
            "lat": f"{lat:.10f}", "lng": f"{lng:.10f}", "row": row, "col": col,
            "accum_pixels": accum,
            "area_delineator_km2": round(float(watershed["area_km2"].iloc[0]), 1),
        })
        print(f"{oid}: megabasin {mb}, cell ({row}, {col}), {accum:,} upstream cells, "
              f"{out[-1]['area_delineator_km2']:,} km²", flush=True)

    with args.out.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    print(f"Wrote {len(out)} outlets to {args.out}")


if __name__ == "__main__":
    main()
