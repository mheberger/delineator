"""
Extend the megabasin outlines in megabasins.db to cover the coastal unit catchments.

delineator looks up which megabasin a point is in, and so which basins{NN}.db
to open, in megabasins.db. Its outlines come from MERIT Hydro's level-2 basins
and leave out most of MERIT-Basins' coastal unit catchments (COMIDs NN9xxxxx),
which data v4 added to l0_basins (see 2_catchments/append_coastal_catchments.py).
In November 2026, 67,228 of the 67,902 coastal catchments lay outside their
megabasin's outline, about 18,000 of them more than 5 km away, so delineate()
couldn't find their megabasin. The farthest, Jan Mayen in megabasin 27, is
some 360 km from Iceland. This script adds each megabasin's coastal catchments
to its outline.

megabasins.db is bundled with the package, so the added parts are kept small:
each coastal catchment is simplified to TOL degrees (about 100 m) before the
union. A point in the slivers that this leaves out is still found, because
the lookup falls back to the nearest outline within search_dist (5 km by
default).

Finally, every hole in an outline is filled, except where another megabasin
lies inside it (megabasin 15 inside 14). In November 2026 the extended
outlines had 651,078 holes. Nearly all were slivers that simplifying
neighbouring coastal catchments separately leaves between them; 13,689 were
0.1 km² (1e-5 square degrees) or larger, mostly water that the coastal
catchments enclose, such as lagoons and inlets. A point in one is in no unit
catchment, so it gets the nearest one within search_dist, as it would
offshore. After filling, 111 holes were left: megabasin 15's, and 110
slivers where a neighbouring outline overlaps.

The bundled megabasins.db was then edited by hand (December 2026), and
re-running this script doesn't reproduce it:
- The overlaps between neighbouring outlines were removed, and with them the
  110 slivers: 1,017 km² of overlap in 60 pairs became 2.2 km² in 11, most
  of it 2.0 km² between megabasins 15 and 17.
- The hole in megabasin 14 was a mistake. It held a piece of megabasin 15's
  outline, in Mali around 16.48 N, 8.21 W, but basins15.db has no unit
  catchments there; basins14.db's 14013519 covers it. That piece of 15 was
  removed and the hole filled.
- The file was saved through GDAL, which names the geometry column GEOMETRY,
  so its R*Tree index is idx_megabasins_GEOMETRY.

Writing the geometries needs SpatiaLite (mod_spatialite), so that the
triggers on the table update its R*Tree index, which delineator reads.
QGIS ships it; pass its bin folder with --spatialite-dir.

Usage (from the repo root, with the package's venv):

    python data_mgmt/4_megabasins/extend_megabasins_with_coastal.py SRC_DB DST_DB BASINS_DIR
        --spatialite-dir "C:\\Program Files\\QGIS 3.44.12\\bin"

SRC_DB is the current megabasins.db and DST_DB the file to write (it must
differ). BASINS_DIR holds basins{NN}.db for all 60 megabasins, with the
coastal catchments appended.
"""

import argparse
import os
import shutil
import sqlite3
import sys
import time
from pathlib import Path

import geopandas as gpd
import shapely
from shapely.geometry import MultiPolygon, Polygon

# Simplification tolerance for the added coastal catchments, in degrees
TOL = 0.001

# Coordinates are snapped to this grid in the unions, in degrees (about 0.1 m)
GRID = 1e-6


def _multipolygon(geom) -> MultiPolygon:
    return MultiPolygon([p for p in shapely.get_parts(geom) if isinstance(p, Polygon)])


def extended_outline(nn: int, old, basins_db: Path):
    """The outline of megabasin nn, with its coastal unit catchments added."""
    coastal = gpd.read_file(basins_db, layer="l0_basins", columns=[],
                            where=f"comid BETWEEN {nn}900000 AND {nn}999999")
    shapely.prepare(old)
    outside = coastal.geometry.values[~shapely.contains(old, coastal.geometry.values)]
    new = old
    if len(outside):
        # Simplifying each catchment before the union is much faster than after
        parts = shapely.make_valid(shapely.simplify(outside, TOL, preserve_topology=True))
        added = shapely.union_all(parts, grid_size=GRID)
        if not added.is_empty:
            new = shapely.make_valid(shapely.union(old, added, grid_size=GRID))
    return _multipolygon(new), len(coastal), len(outside)


def fill_holes(outlines: list) -> tuple[list, int, int]:
    """
    Fill the holes in each outline, except where another outline lies inside
    them. Returns the new outlines, the number of holes filled entirely, and
    the number that meet another outline, which are filled only outside it.
    """
    tree = shapely.STRtree(outlines)
    filled, n_filled, n_kept = [], 0, 0
    for i, geom in enumerate(outlines):
        holes = [Polygon(ring) for part in geom.geoms for ring in part.interiors]
        if not holes:
            filled.append(geom)
            continue
        fills = []
        for hole in holes:
            others = [outlines[j] for j in tree.query(hole, predicate="intersects") if j != i]
            if others:
                n_kept += 1
                hole = shapely.difference(hole, shapely.union_all(others), grid_size=GRID)
            else:
                n_filled += 1
            if not hole.is_empty:
                fills.append(hole)
        exteriors = shapely.union_all([geom] + fills, grid_size=GRID)
        filled.append(_multipolygon(shapely.make_valid(exteriors)))
    return filled, n_filled, n_kept


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("src_db", type=Path, help="the current megabasins.db")
    ap.add_argument("dst_db", type=Path, help="the megabasins.db to write")
    ap.add_argument("basins_dir", type=Path, help="folder holding basins{NN}.db")
    ap.add_argument("--spatialite-dir", type=Path,
                    help="folder holding mod_spatialite and its DLLs, e.g. QGIS's bin folder")
    args = ap.parse_args(argv)

    if args.src_db.resolve() == args.dst_db.resolve():
        ap.error("dst_db must differ from src_db")

    mega = gpd.read_file(args.src_db, layer="megabasins").sort_values("basin")
    basins = [int(nn) for nn in mega["basin"]]
    extended = []
    for nn, old in zip(basins, mega.geometry):
        t0 = time.time()
        new, n_coastal, n_outside = extended_outline(nn, old, args.basins_dir / f"basins{nn}.db")
        extended.append(new)
        print(f"[{nn}] {n_coastal:,} coastal catchments, {n_outside:,} outside the outline; "
              f"vertices {shapely.get_num_coordinates(old):,} -> {shapely.get_num_coordinates(new):,}, "
              f"polygons {len(shapely.get_parts(old))} -> {len(new.geoms)}; {time.time() - t0:.0f} s",
              flush=True)

    outlines, n_filled, n_kept = fill_holes(extended)
    print(f"filled {n_filled:,} holes, and {n_kept} more outside the other megabasins they meet; "
          f"vertices {int(shapely.get_num_coordinates(extended).sum()):,} -> "
          f"{int(shapely.get_num_coordinates(outlines).sum()):,}", flush=True)
    rows = [(shapely.to_wkb(geom), nn) for geom, nn in zip(outlines, basins)]

    shutil.copyfile(args.src_db, args.dst_db)
    if args.spatialite_dir:
        os.add_dll_directory(str(args.spatialite_dir))
        os.environ["PATH"] = str(args.spatialite_dir) + os.pathsep + os.environ["PATH"]
    conn = sqlite3.connect(args.dst_db)
    try:
        conn.enable_load_extension(True)
        conn.load_extension("mod_spatialite")
        with conn:
            conn.executemany("UPDATE megabasins SET geometry = GeomFromWKB(?, 4326) WHERE basin = ?", rows)
        n_index = conn.execute("SELECT count(*) FROM idx_megabasins_geometry").fetchone()[0]
        conn.execute("VACUUM")
    finally:
        conn.close()

    print(f"wrote {args.dst_db}: {len(rows)} outlines, {n_index} rows in the R*Tree index, "
          f"{args.src_db.stat().st_size / 1e6:.1f} MB -> {args.dst_db.stat().st_size / 1e6:.1f} MB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
