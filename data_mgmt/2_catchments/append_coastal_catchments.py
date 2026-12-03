"""
When I created my sqlite catchments databases, I forgot to add the coastal catchments.
Go back in and append them!

Run once on databases without them: l0_basins has no primary key, so a second
run would add every coastal catchment again.

Notes from the November 2026 run (data v4):
- Megabasin 49 has no coastal catchments file.
- fixed_11.shp holds megabasin 11's coastal catchments (East Africa), but its
  COMIDs have the prefix 77 (77900001-77901298), which clashes with
  megabasin 77's own. Every COMID is given its megabasin's prefix below.
- The bundled src/delineator/data/basins27.db is a copy of basins27.db here.
- Coastal catchment 46900001 (15.5 km²) was deleted from basins46.db
  afterwards. It lies inside megabasin 28's outline in megabasins.db, so a
  point in it was looked up in basins28.db, which doesn't cover it.
- Afterwards, the raster masks (0_raster/mask_rasters.py) and the megabasin
  outlines (4_megabasins/extend_megabasins_with_coastal.py) were rebuilt to
  cover the coastal catchments.
"""
import os

import shapely.wkb as shapely_wkb
from shapely.geometry import Polygon, MultiPolygon
import sqlite3
import geopandas as gpd
from typing import Optional


def _to_multipolygon_wkb(geom) -> Optional[bytes]:
    """Convert a Shapely geometry to WKB bytes, promoting Polygon → MultiPolygon."""
    if geom is None or geom.is_empty:
        return None
    if isinstance(geom, Polygon):
        geom = MultiPolygon([geom])
    return shapely_wkb.dumps(geom)


BASINS = [11,12,13,14,15,16,17,18,21,22,23,24,25,26,27,28,29,31,32,33,34,35,36,41,42,43,44,45,46,47,48,49,51,52,53,54,55,56,57,61,62,63,64,65,66,67,71,72,73,74,75,76,77,78,81,82,83,84,85,86]

assert len(BASINS) == 60

for basin in BASINS:
    print(f"Processing basin {basin}...")
    fname = rf'C:\Data\GIS\MERITBasins\coastal_hillslopes\fixed\fixed_{basin}.shp'
    if not os.path.exists(fname):
        print(f"  {fname} does not exist. Skipping...")
        continue

    gdf = gpd.read_file(fname)

    conn = sqlite3.connect(rf"C:\Users\mheberger\Documents\watershed_app\static\data\basins{basin}.db")
    conn.enable_load_extension(True)
    conn.load_extension("mod_spatialite")
    cur = conn.cursor()

    rows = []

    for _, row in gdf.iterrows():
        geom_bytes = _to_multipolygon_wkb(row.geometry)
        if geom_bytes is None:
            continue
        # Coastal COMIDs are NN9xxxxx, where NN is the megabasin. Force the
        # prefix, because fixed_11.shp has 77 instead of 11.
        comid = basin * 1_000_000 + int(row["comid"]) % 1_000_000
        rows.append((
            comid,
            1,
            round(float(row["unitarea"]), 2),
            0,
            geom_bytes,
        ))

    cur.executemany(
        """
        INSERT OR REPLACE INTO l0_basins
            (comid, member_count, area_km2, nextdown, geometry)
        VALUES (?, ?, ?, ?, GeomFromWKB(?, 4326))
        """,
        rows,
    )

    # Note the spatial index is updated automatically because the db has "triggers" enabled

    conn.commit()
    conn.close()
    print(f"  Wrote {len(rows)} rows → table l0_basins")
