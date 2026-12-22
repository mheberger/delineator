"""
Correct uparea in rivers35.db for the reaches at and below the 180° meridian.

94 unit catchments with a river reach cross the 180° meridian in megabasin
35. Their area_km2 was wrong in basins35.db: up to hundreds of thousands of
km², where the true areas are tens of km². The same error is in the uparea of
those reaches and of every reach downstream of them, 306 in all. The areas in
basins35.db were corrected in QGIS in December 2026. This script carries the
correction over to rivers35.db.

uparea is the area of the reach's own unit catchment plus those of all the
reaches upstream of it. So the script adds up area_km2 from the corrected
basins35.db, going downstream along nextdownid, and writes the sums to the
reaches at or below a catchment that crosses 180°. The other reaches keep the
values from MERIT-Basins, which agree with the sums to within 0.3 km² of up to
490,000 (rounding).

Nothing else in rivers35.db is wrong: the lengthkm of the reaches that cross
180° matches their geometry.

The script stops without changing anything if:
  - area_km2 in basins35.db is still wrong for a catchment that crosses 180°
  - a reach has no unit catchment, or nextdownid leads nowhere or in a circle
  - the uparea of a reach that has nothing to do with 180° differs from the
    sum by more than 0.5 km²

basins35.db is only read. rivers35.db is changed in place, in a single
transaction, so work on a copy. Running the script again changes nothing.

Use the two corrected files together. delineate() combines areas from both, so
with only one of them corrected, some high-res areas near 180° come out far
too large. Both files need new hashes in constants.HASHES, and a new
constants.DATA_DIR_NAME.

Usage (from the repo root, with the package's venv):

    python data_mgmt/3_rivers/fix_uparea_past_180.py BASINS35.db RIVERS35.db --dry-run
    python data_mgmt/3_rivers/fix_uparea_past_180.py BASINS35.db RIVERS35.db

Matthew Heberger, December 2026
"""

import argparse
import sqlite3
import sys
from collections import Counter
from contextlib import closing
from pathlib import Path

import geopandas as gpd
from pyproj import Geod

# Largest difference allowed between a sum of areas and an uparea that is
# known to be right, km². The largest in the December 2026 data is 0.29.
TOLERANCE_KM2 = 0.5


def connect(path: Path, mode: str) -> sqlite3.Connection:
    """Open a database that must already exist. *mode* is "ro" (read-only) or "rw"."""
    return sqlite3.connect(f"{path.resolve().as_uri()}?mode={mode}", uri=True)


def crossing_catchments(basins_db: Path) -> set[int]:
    """
    COMIDs of the unit catchments that cross 180°, once their area_km2 is checked.

    The data has longitudes above 180 east of the meridian, so a catchment
    that crosses it is one polygon, with 180 between its west and east edges.
    """
    gdf = gpd.read_file(basins_db, layer="l0_basins", bbox=(179.999, -90, 180.001, 90))
    bounds = gdf.bounds
    gdf = gdf[(bounds["minx"] < 180) & (bounds["maxx"] > 180)]
    if gdf.empty:
        sys.exit(f"No unit catchment in {basins_db} crosses 180°. Is it megabasin 35?")

    geod = Geod(ellps="WGS84")
    true_area = gdf.geometry.apply(lambda polygon: abs(geod.geometry_area_perimeter(polygon)[0]) / 1e6)
    wrong = gdf[(gdf["area_km2"] - true_area).abs() > 0.1]
    if len(wrong):
        sys.exit(f"area_km2 in {basins_db} is wrong for {len(wrong)} of the {len(gdf)} unit catchments that "
                 f"cross 180°, for example {wrong['comid'].iloc[0]}. Correct it first.")
    return set(gdf["comid"].astype(int))


def upstream_areas(next_down: dict[int, int], area: dict[int, float]) -> dict[int, float]:
    """Total area_km2 of each reach's unit catchment and all those upstream of it."""
    total = {comid: area[comid] for comid in next_down}
    waiting_for = Counter(down for down in next_down.values() if down)
    ready = [comid for comid in next_down if not waiting_for[comid]]  # the headwaters
    n_done = 0
    while ready:
        comid = ready.pop()
        n_done += 1
        down = next_down[comid]
        if down:
            total[down] += total[comid]
            waiting_for[down] -= 1
            if not waiting_for[down]:
                ready.append(down)
    if n_done != len(next_down):
        sys.exit(f"nextdownid goes in a circle for some of {len(next_down) - n_done} reaches.")
    return total


def main():
    parser = argparse.ArgumentParser(description="Correct uparea in rivers35.db for the reaches at and below 180°.")
    parser.add_argument("basins_db", type=Path, help="basins35.db with corrected areas (only read)")
    parser.add_argument("rivers_db", type=Path, help="rivers35.db to correct in place; use a copy")
    parser.add_argument("--dry-run", action="store_true", help="check everything and change nothing")
    args = parser.parse_args()
    for path in (args.basins_db, args.rivers_db):
        if not path.is_file():
            sys.exit(f"File not found: {path}")

    crossing = crossing_catchments(args.basins_db)
    with closing(connect(args.basins_db, "ro")) as conn:
        area = dict(conn.execute("SELECT comid, area_km2 FROM l0_basins"))

    with closing(connect(args.rivers_db, "ro" if args.dry_run else "rw")) as conn:
        rows = conn.execute("SELECT comid, uparea, nextdownid FROM rivers").fetchall()
        uparea = {comid: value for comid, value, _ in rows}
        next_down = {comid: down for comid, _, down in rows}

        if missing := [comid for comid in next_down if comid not in area]:
            sys.exit(f"{len(missing)} reaches have no unit catchment, for example {missing[0]}.")
        if broken := [comid for comid, down in next_down.items() if down and down not in next_down]:
            sys.exit(f"nextdownid of {len(broken)} reaches is not in the table, for example that of {broken[0]}.")
        total = upstream_areas(next_down, area)

        # The reaches to correct: those in a catchment that crosses 180°, and all downstream of them
        affected = set()
        for comid in crossing & next_down.keys():
            while comid and comid not in affected:
                affected.add(comid)
                comid = next_down[comid]

        # Is uparea really the sum of the areas? The other reaches tell.
        others = [abs(total[comid] - uparea[comid]) for comid in next_down if comid not in affected]
        print(f"{len(crossing)} unit catchments cross 180°, {len(crossing & next_down.keys())} of them with a reach")
        print(f"{len(others):,} reaches are not affected; their uparea is within {max(others):.2f} km² of the sum")
        if max(others) > TOLERANCE_KM2:
            sys.exit(f"That is more than {TOLERANCE_KM2} km², so something else is wrong. Nothing was changed.")

        new = {comid: round(total[comid], 2) for comid in sorted(affected)}
        changes = [(value, comid) for comid, value in new.items() if value != uparea[comid]]
        print(f"{len(affected)} reaches are at or below 180°; uparea is to be corrected for {len(changes)}")
        for value, comid in sorted(changes, reverse=True)[:5]:
            print(f"    {comid}: {uparea[comid]:>12,.2f} -> {value:>12,.2f} km²")
        if len(changes) > 5:
            print(f"    ... and {len(changes) - 5} smaller ones")

        if args.dry_run:
            print("Dry run: nothing was changed.")
            return
        if not changes:
            print("Nothing to do.")
            return

        with conn:  # one transaction: all of the changes, or none
            conn.executemany("UPDATE rivers SET uparea = ? WHERE comid = ?", changes)
            stored = dict(conn.execute("SELECT comid, uparea FROM rivers"))
            if stored != uparea | new:
                raise RuntimeError("The table doesn't hold the values it should. Nothing was changed.")
        print(f"Corrected {len(changes)} reaches in {args.rivers_db}")


if __name__ == "__main__":
    main()
