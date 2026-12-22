"""
Add a unit catchment to l0_basins for each inland sink where river reaches
end and MERIT-Basins left a gap.

Where two or more reaches meet, MERIT-Basins starts a new reach and a new
unit catchment below the confluence. Where they meet in an inland sink, there
are no cells left for a reach, so the sink cell and the slopes that drain
straight into it belong to no unit catchment. A few small closed basins,
which drain less than the 25 km² reach threshold to their sink, have no
reach and no unit catchment at all. find_catchment_gaps.py finds these gaps
(outcome "sink") and writes them to a GeoPackage. This script adds each one
to l0_basins of basins{NN}.db as a "sink catchment":

  comid         NN8xxxxx: the megabasin, an 8 as the third digit (no other
                unit catchment has one; regular ones have 0 or 1, coastal
                ones 9), and a sequence number, in the order of gap_id
  member_count  1
  area_km2      the polygon's ellipsoidal area, rounded to 0.01 km²
  nextdown      0
  geometry      the gap's polygon, which follows the raster's pixel edges

and sets the nextdown of every unit catchment whose reach ends in the sink
(the "inflow" column) to the new COMID. Those catchments all had nextdown 0
before, as the reaches ended in the sink; the script checks this. So the
sink catchment becomes the outlet of the whole endorheic basin: a watershed
delineated at the sink includes every reach that ends there, where before
it could include only one of them.

Sink catchments are not added to catchment_hierarchy or levels L1 to L4.
They are never upstream of another unit catchment, and
get_hierarchical_basins only ever sees upstream catchments.

The polygons lie inside the megabasin outline in megabasins.db, because
find_catchment_gaps.py only looks there. The raster masks
(0_raster/mask_rasters.py) keep every pixel in the megabasin outline, so the
rasters already hold data under them; find_catchment_gaps.py found the gaps
in those rasters.

Run once on databases without sink catchments: the script stops if a COMID
with an 8 as the third digit is already in l0_basins. --dry-run checks
everything and changes nothing. --revert undoes a run: it deletes the sink
catchments and sets the nextdown of every catchment that pointed at one back
to 0.

Notes from the December 2026 run (data v4):
- find_catchment_gaps.py found 4,905 gaps that drain to an inland sink in
  50 megabasins, 10,650 km² in all. 4,884 have reaches flowing in (2 in
  most, up to 4); 21 are closed basins with none. Everything else it found
  is slivers of a few pixels: about 900,000 along the megabasin outlines,
  covered by the neighbouring megabasin's catchments (399 of 400 sampled in
  megabasin 77), and about 3,000 inside or between catchments.
- 4,898 sink catchments were added to 42 basins DBs, and 10,060 terminal
  catchments re-pointed; 7 gaps were skipped (see sink_catchments). Of the
  4,889 inland points where two or more terminal reaches end, 4,885 got a
  sink catchment; the other 4 lie outside their own megabasin's outline.
  The review GeoPackage and the log are in
  C:\\Data\\GIS\\MERITBasins\\catchment_gaps.
- Sink catchment 76800003 in Jamaica (sink at 18.28, -77.0992) first came
  out at only 0.13 km²: the v4 rasters were blank (247) over the rest of its
  gap, because the old megabasin outline the raster mask used had a hole
  there. It was the only inland hole of that kind the scan reported. The
  same day, accum76.tif and flowdir76.tif were re-masked from the v3 sources
  with the hole-free megabasins.db (0_raster/mask_rasters.py). That added
  3,398 pixels: 2,015 in the hole and the rest in slivers along the coast of
  Cuba; no pixel was removed or changed. Then this script was run with
  --revert for 76, find_catchment_gaps.py re-run for 76, and this script run
  again: 76800003 is now 19.11 km², and the other three sink catchments in
  76 came out the same.
- At the largest sinks the watershed area (the inflowing reaches' uparea
  plus the sink catchment) can differ from the raster's flow accumulation
  at the sink by several percent: the Caspian (28) by -17%, the Aral (46)
  by +8%. The difference is already in MERIT-Basins' uparea of the main
  inflowing reach, not in the sink catchment.
- 46, 47 and 66 were re-run on 2026-12-22, for data v5, to fix four errors.
  The first run of find_catchment_gaps.py used delineator 3.0.0's
  util.pixel_area, with the geocentric radius: 0.67% too large at the
  equator, 0.8% too small at 60°. It now uses the WGS84 ellipsoid, which
  matches MERIT's uparea. Recomputing every sink gap in the review
  GeoPackage with the old formula reproduced each recorded inflow list and
  n_stream_px; with the new one, only these came out differently:
    * 46003621 now drains to sink catchment 46800021 (49.4825, 65.2742). Its
      0.11 km reach carries 25.1 km² (MERIT uparea) into the sink, which the
      old formula put at 24.995. The watershed at the sink grew from 49.4 to
      74.5 km².
    * 46014699 now drains to 46800068 (47.285, 63.6867): 25.06 km², put at
      24.936. From 1,046.3 to 1,071.4 km².
    * 47006165 now drains to 47800031 (46.1733, 105.5): 25.07 km², put at
      24.971. From 2,671.1 to 2,696.2 km².
    * Gap 4357 in gaps_66 (25.9 km², sink at -24.2275, -67.6458, in the
      Atacama) had been skipped, with 2 cells draining the reach threshold.
      Only the sink does, so it is now sink catchment 66800055, joining
      66006583 (6,614 km²) and 66007548 (194 km²): from 6,614.0 to
      6,833.6 km². It took its number in gap_id order, so the old
      66800055-66800117 are now 66800056-66800118.
  The steps were --revert, find_catchment_gaps.py (66 with its v5 rasters)
  and this script, on copies of the three DBs. Nothing else in them changed.
  The totals are now 4,899 sink catchments in 42 megabasins and 10,065
  re-pointed catchments, with 6 gaps skipped. The review layers and the log
  are in catchment_gaps_2026-12-22.gpkg and append_log_2026-12-22.txt, beside
  the first run's.

Usage (from the repo root, with the package's venv):

    python data_mgmt/2_catchments/append_sink_catchments.py GAPS.gpkg BASINS_DIR --dry-run
    python data_mgmt/2_catchments/append_sink_catchments.py GAPS.gpkg BASINS_DIR --basin 77

Matthew Heberger, December 2026
"""

import argparse
import sqlite3
import sys
from pathlib import Path

import geopandas as gpd
import pyogrio
import shapely
from shapely.geometry import MultiPolygon

SINK_DIGIT = 8


def sink_catchments(nn: int, gaps: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    The gaps that become sink catchments: those that drain to an inland sink.

    Most have reaches flowing in. A few are small closed basins with none,
    which drain less than the reach threshold to their sink.

    delineator snaps an outlet to a cell that drains at least the reach
    threshold, and treats such a cell in a sink catchment as downstream of
    every reach that flows in. So the sink must be the only such cell when
    reaches flow in, and there must be none when no reach does. Gaps that
    fail this are left out and listed. In the December 2026 run, 7 of 4,905
    failed: 5 "closed basins" at megabasin borders, where the reaches that
    end in the sink belong to the neighbouring megabasin (whose catchments
    the scan of this megabasin does not see), and 2 sinks with a second
    reach-sized stream in the gap.
    """
    sel = gaps[gaps["outcome"] == "sink"]
    expected = (sel["n_inflow"] > 0).astype(int)
    bad = sel["n_stream_px"] != expected
    for g in sel[bad].itertuples():
        print(f"[{nn}] skipping gap {g.gap_id} at {g.out_lat},{g.out_lon} ({g.area_km2:.1f} km2): "
              f"{g.n_inflow} reaches flow in, {g.n_stream_px} cells drain the reach threshold")
    return sel[~bad].sort_values("gap_id").reset_index(drop=True)


def append_basin(nn: int, gaps: gpd.GeoDataFrame, basins_db: Path, dry_run: bool) -> int:
    sel = sink_catchments(nn, gaps)
    print(f"[{nn}] {len(sel):,} sink catchments, {sel.area_km2.sum():,.1f} km2, "
          f"from {len(gaps):,} gaps")
    if not len(sel):
        return 0
    if len(sel) > 99_999:
        raise ValueError(f"[{nn}] too many sink catchments for a 5-digit sequence number")

    first = nn * 1_000_000 + SINK_DIGIT * 100_000
    comids = [first + k for k in range(1, len(sel) + 1)]

    conn = sqlite3.connect(basins_db)
    try:
        conn.enable_load_extension(True)
        conn.load_extension("mod_spatialite")
        n_old = conn.execute("SELECT COUNT(*) FROM l0_basins WHERE comid BETWEEN ? AND ?",
                             (first, first + 99_999)).fetchone()[0]
        if n_old:
            raise ValueError(f"[{nn}] l0_basins already holds {n_old} sink catchments; "
                             f"this script runs only once")

        rows, updates = [], []
        for comid, g in zip(comids, sel.itertuples(index=False)):
            geom = g.geometry
            if geom.geom_type == "Polygon":
                geom = MultiPolygon([geom])
            if not geom.is_valid:
                raise ValueError(f"[{nn}] gap {g.gap_id}: invalid geometry")
            rows.append((comid, 1, round(float(g.area_km2), 2), 0, shapely.to_wkb(geom)))
            if g.n_inflow > 0:
                for inflow in str(g.inflow).split(","):
                    updates.append((comid, int(inflow)))

        # Every reach that ends in a sink must end there and nowhere else
        inflows = [c for _, c in updates]
        if len(set(inflows)) != len(inflows):
            raise ValueError(f"[{nn}] a unit catchment flows into more than one sink")
        for comid, inflow in updates:
            row = conn.execute("SELECT nextdown FROM l0_basins WHERE comid = ?", (inflow,)).fetchone()
            if row is None:
                raise ValueError(f"[{nn}] inflow {inflow} (to {comid}) is not in l0_basins")
            if row[0] != 0:
                raise ValueError(f"[{nn}] inflow {inflow} (to {comid}) has nextdown {row[0]}, not 0")

        if dry_run:
            print(f"[{nn}]   dry run: would add {len(rows):,} rows, COMIDs {comids[0]}-{comids[-1]}, "
                  f"and re-point {len(updates):,} terminal catchments")
            return len(rows)

        with conn:
            conn.executemany(
                """
                INSERT INTO l0_basins (comid, member_count, area_km2, nextdown, geometry)
                VALUES (?, ?, ?, ?, GeomFromWKB(?, 4326))
                """,
                rows,
            )
            # The spatial index is updated by the table's triggers
            conn.executemany("UPDATE l0_basins SET nextdown = ? WHERE comid = ?", updates)

        n_idx = conn.execute("SELECT COUNT(*) FROM idx_l0_basins_geometry WHERE pkid IN "
                             f"(SELECT rowid FROM l0_basins WHERE comid BETWEEN {first} AND {first + 99_999})"
                             ).fetchone()[0]
        if n_idx != len(rows):
            raise RuntimeError(f"[{nn}] {n_idx} of {len(rows)} new rows are in the spatial index")
        print(f"[{nn}]   added {len(rows):,} rows, COMIDs {comids[0]}-{comids[-1]}; "
              f"re-pointed {len(updates):,} terminal catchments")
    finally:
        conn.close()
    return len(rows)


def revert_basin(nn: int, basins_db: Path) -> int:
    """
    Remove the sink catchments from basins{NN}.db and set the nextdown of
    the catchments that drained into them back to 0, which is what it was.
    """
    first = nn * 1_000_000 + SINK_DIGIT * 100_000
    conn = sqlite3.connect(basins_db)
    try:
        conn.enable_load_extension(True)
        conn.load_extension("mod_spatialite")
        with conn:
            n_up = conn.execute("UPDATE l0_basins SET nextdown = 0 WHERE nextdown BETWEEN ? AND ?",
                                (first, first + 99_999)).rowcount
            # The spatial index is updated by the table's triggers
            n_del = conn.execute("DELETE FROM l0_basins WHERE comid BETWEEN ? AND ?",
                                 (first, first + 99_999)).rowcount
    finally:
        conn.close()
    print(f"[{nn}] removed {n_del:,} sink catchments; reset nextdown of {n_up:,} catchments to 0")
    return n_del


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("gaps", type=Path, help="GeoPackage from find_catchment_gaps.py (layers gaps_{NN})")
    ap.add_argument("basins_dir", type=Path, help="folder holding basins{NN}.db, changed in place")
    ap.add_argument("--basin", type=int, nargs="+", help="megabasin IDs (default: every layer in GAPS)")
    ap.add_argument("--dry-run", action="store_true", help="check everything, change nothing")
    ap.add_argument("--revert", action="store_true",
                    help="remove the sink catchments instead, and reset the nextdown of the "
                         "catchments that drained into them to 0")
    args = ap.parse_args(argv)

    layers = {int(name[len("gaps_"):]): name for name, _ in pyogrio.list_layers(args.gaps)
              if name.startswith("gaps_")}
    basins = args.basin or sorted(layers)
    total = 0
    for nn in basins:
        if nn not in layers:
            print(f"[{nn}] no layer gaps_{nn} in {args.gaps.name}; skipping")
            continue
        if args.revert:
            if not args.dry_run:
                total += revert_basin(nn, args.basins_dir / f"basins{nn}.db")
            continue
        gaps = gpd.read_file(args.gaps, layer=layers[nn])
        total += append_basin(nn, gaps, args.basins_dir / f"basins{nn}.db", args.dry_run)
    done = "removed" if args.revert else "to add" if args.dry_run else "added"
    print(f"{total:,} sink catchments {done} in all")
    return 0


if __name__ == "__main__":
    sys.exit(main())
