import sqlite3
import warnings
from contextlib import closing
import geopandas as gpd
import numpy as np
import pytest
from delineator.spatial import (
    _find_with_geopandas,
    _get_rtree_table,
    _point_in_polygon_analysis,
    _sql_in_list,
)
from shapely.geometry import Point, box
from pathlib import Path


MYDIR = Path(__file__).parent.parent


def test_find_with_geopandas():
    """
    The lower-level lookup finds the unit catchment that contains a point.

    Uses the bundled Iceland data (megabasin 27). basins27.db has an R*Tree
    index, so this covers the index pre-filter followed by the exact
    containment test. No search distance is passed, so only exact containment
    is tried. Note that shapely points are (lng, lat).
    """
    dbfile = MYDIR / "src" / "delineator" / "data" / "basins27.db"
    with closing(sqlite3.connect(dbfile)) as conn:
        mypoint = Point(-21.004, 63.938)
        result = _find_with_geopandas(conn, mypoint, "l0_basins", "geometry", "comid", 1000)
        assert result == 27001411


def test_point_in_polygon_analysis():
    """
    The public wrapper returns the same unit catchment as the lower-level lookup.

    Same Iceland point as test_find_with_geopandas, but called the way
    core.delineate calls it, with the default 10 km nearest-feature fallback
    switched on. A point inside a catchment must still give an exact match.
    """
    dbfile = MYDIR / "src" / "delineator" / "data" / "basins27.db"
    with closing(sqlite3.connect(dbfile)) as conn:
        mypoint = Point(-21.004, 63.938)
        result = _point_in_polygon_analysis(conn, mypoint, "l0_basins", "geometry", "comid", 1000)
        assert result == 27001411


def test_find_bad_point():
    """
    A point outside every catchment returns None instead of raising.

    The point is in the Canadian Arctic (lng -100, lat 74), far outside the
    Iceland data and beyond the 10 km nearest-feature fallback. core.delineate
    relies on getting None here so it can log a warning and return no result.
    """
    dbfile = MYDIR / "src" / "delineator" / "data" / "basins27.db"
    with closing(sqlite3.connect(dbfile)) as conn:
        mypoint = Point(-100.004, 73.938)
        result = _point_in_polygon_analysis(
            conn, mypoint, "l0_basins", "geometry", "comid", 1000
        )
        assert result is None


# ── megabasins.db regression tests ───────────────
# Commit 112018c dropped Greenland from megabasins.db and VACUUMed it, which
# renumbered megabasin 85's rowid without rebuilding the R*Tree. Every outlet
# in megabasin 85 then failed with "not in any megabasin".

def _megabasin_rows():
    """
    Return (rowid, basin ID, shapely geometry) for every row in the bundled megabasins.db.

    The rowid is included because the R*Tree index refers to rows by rowid
    (its pkid column), not by basin ID. The file is read with geopandas, as
    the package reads it at runtime; its FIDs are the rowids.
    """
    from delineator.constants import MEGABASINS_DB_FILE
    gdf = gpd.read_file(MEGABASINS_DB_FILE, layer="megabasins", fid_as_index=True)
    return [(int(fid), int(basin), geom) for fid, basin, geom in zip(gdf.index, gdf["basin"], gdf.geometry, strict=True)]


def test_megabasins_match_valid_list():
    """
    The basin IDs in megabasins.db are exactly constants.VALID_MEGABASINS (65 of them).

    Catches a megabasin added to or dropped from the database or the list
    without the other being updated. This test passed even on the broken
    file from 112018c, because all 60 IDs were still present. The two tests
    below are the ones that catch that bug.
    """
    from delineator.constants import VALID_MEGABASINS
    assert sorted(basin for _, basin, _ in _megabasin_rows()) == sorted(VALID_MEGABASINS)


def test_megabasins_rtree_matches_table():
    """
    Every megabasin row has one R*Tree entry, and that entry's box covers its polygon.

    Checks three things:
    - every rowid in the table has an index entry (pkid)
    - each entry's box contains the polygon's real bounds
    - no index entry is left over without a matching row

    This catches an index that was not rebuilt after rows were deleted or
    renumbered, as happened in 112018c. The 1e-4 degree tolerance is there
    because R*Tree stores boxes as float32, rounded outward, so they are
    slightly larger than the exact float64 bounds.
    """
    from delineator.constants import MEGABASINS_DB_FILE
    with closing(sqlite3.connect(MEGABASINS_DB_FILE)) as conn:
        rtree = {pkid: (xmin, xmax, ymin, ymax) for pkid, xmin, xmax, ymin, ymax in
                 conn.execute("SELECT pkid, xmin, xmax, ymin, ymax FROM idx_megabasins_geometry")}
    for rowid, basin, geom in _megabasin_rows():
        assert rowid in rtree, f"megabasin {basin} (rowid {rowid}) has no R*Tree entry"
        minx, miny, maxx, maxy = geom.bounds
        xmin, xmax, ymin, ymax = rtree.pop(rowid)
        # R*Tree boxes are float32, rounded outward
        assert xmin <= minx + 1e-4 and xmax >= maxx - 1e-4, f"megabasin {basin}: stale x bounds"
        assert ymin <= miny + 1e-4 and ymax >= maxy - 1e-4, f"megabasin {basin}: stale y bounds"
    assert not rtree, f"R*Tree entries with no matching row: {sorted(rtree)}"


def test_every_megabasin_is_found():
    """
    A point inside each megabasin resolves to that megabasin through the runtime lookup.

    This is the end-to-end version of the check above. It uses the same
    lookup call as step 2 of core.delineate. The test point is shapely's
    representative_point(), which is always inside the polygon, unlike the
    centroid. All failures are collected and reported together rather than
    stopping at the first one. With the broken 112018c file, this reports
    [(85, None)].
    """
    from delineator.constants import MEGABASINS_DB_FILE
    failures = []
    with closing(sqlite3.connect(MEGABASINS_DB_FILE)) as conn:
        for _, basin, geom in _megabasin_rows():
            found = _point_in_polygon_analysis(conn, geom.representative_point(), table="megabasins",
                                               geom_col="geometry", id_col="basin", search_dist_km=5)
            if found != basin:
                failures.append((basin, found))
    assert not failures, f"(expected, found): {failures}"


def test_megabasins_rtree_is_found():
    """
    The lookup finds the R*Tree index of the bundled megabasins.db.

    Without it, every lookup reads all 60 outlines, about 14 times slower,
    though the answers are the same. See the test below for how that
    happened.
    """
    from delineator.constants import MEGABASINS_DB_FILE
    with closing(sqlite3.connect(MEGABASINS_DB_FILE)) as conn:
        assert _get_rtree_table(conn, "megabasins", "geometry") is not None


def test_get_rtree_table_ignores_the_case_of_the_name():
    """
    The R*Tree index is found whatever the case of its name, and its name is returned as stored.

    SpatiaLite names the index idx_{table}_{geometry column}, keeping the
    case of the column's name, and files saved from QGIS or GDAL call the
    column GEOMETRY. The megabasins.db of December 2026 was saved that way,
    and the lookup, which matched idx_megabasins_geometry exactly, missed its
    index.
    """
    with closing(sqlite3.connect(":memory:")) as conn:
        conn.execute("CREATE VIRTUAL TABLE idx_megabasins_GEOMETRY USING rtree(pkid, xmin, xmax, ymin, ymax)")
        assert _get_rtree_table(conn, "megabasins", "geometry") == "idx_megabasins_GEOMETRY"
        assert _get_rtree_table(conn, "megabasins", "geom") is None


def test_megabasin_outlines_have_no_holes():
    """
    The megabasin outlines have no holes, except where another megabasin fills them.

    Extending the outlines with the coastal unit catchments left 651,078
    holes, nearly all slivers between coastal catchments, plus lagoons and
    inlets. A point in one was in no megabasin, unless the 5 km search
    distance reached an outline. All of them are filled now, as is the hole
    in megabasin 14 covered in the test below.

    In Fiji, megabasin 55 surrounds seven single cells of 59, where a stream
    that crosses 180° flows from corner to corner (see test_islands.py).
    """
    import shapely
    from shapely.geometry import Polygon

    outlines = {basin: geom for _, basin, geom in _megabasin_rows()}
    holes = [(basin, Polygon(ring)) for basin, geom in outlines.items()
             for part in shapely.get_parts(geom) for ring in part.interiors]
    gaps = [(basin, hole.area) for basin, hole in holes
            if not any(hole.difference(geom).area < 1e-6 * hole.area
                       for other, geom in outlines.items() if other != basin and geom.intersects(hole))]
    assert not gaps, f"(megabasin, hole area in square degrees): {gaps}"
    assert {basin for basin, _ in holes} <= {55}


def test_point_in_the_old_enclave_is_in_megabasin_14():
    """
    A point in what was a hole in megabasin 14's outline, in Mali, is found in megabasin 14.

    The hole, about 64 km², held a piece of megabasin 15's outline, but
    basins15.db has no unit catchments there: basins14.db's 14013519 covers
    it. So a point there was looked up in basins15.db and failed with "not in
    any unit catchment". In December 2026 that piece of 15 was removed and
    the hole filled. Only megabasin 14 may contain the point, so the answer
    doesn't depend on the order in which the lookup tries its candidates.
    """
    from delineator.constants import MEGABASINS_DB_FILE
    point = Point(-8.2143, 16.4807)  # shapely points are (lng, lat)
    assert [basin for _, basin, geom in _megabasin_rows() if geom.contains(point)] == [14]
    with closing(sqlite3.connect(MEGABASINS_DB_FILE)) as conn:
        found = _point_in_polygon_analysis(conn, point, table="megabasins", geom_col="geometry",
                                           id_col="basin", search_dist_km=5)
    assert found == 14


# ── defensive paths, on a small GeoPackage ───────
# The bundled databases all have an R*Tree index and integer IDs, so these
# paths are tested on three 1-degree squares in a GeoPackage with text IDs.
# A GeoPackage is SQLite, and GDAL reads it as it reads the SpatiaLite files.

SQUARE_NAMES = ["A", "O'Brien", "C"]


def _write_squares(path: Path, with_rtree: bool) -> Path:
    """
    Write three squares side by side, named A, O'Brien and C, to a GeoPackage.

    With with_rtree, add an R*Tree index under SpatiaLite's name for it,
    idx_squares_geom, which the lookup uses. GDAL's own GeoPackage index
    (rtree_squares_geom) is left out, as the lookup doesn't look for it.
    """
    squares = [box(i, 0, i + 1, 1) for i in range(len(SQUARE_NAMES))]
    gdf = gpd.GeoDataFrame({"name": SQUARE_NAMES}, geometry=squares, crs="EPSG:4326")
    gdf.to_file(path, layer="squares", driver="GPKG", SPATIAL_INDEX="NO")
    if with_rtree:
        with closing(sqlite3.connect(path)) as conn:
            conn.execute("CREATE VIRTUAL TABLE idx_squares_geom USING rtree(pkid, xmin, xmax, ymin, ymax)")
            # The R*Tree refers to rows by rowid, the GeoPackage's fid
            fids = dict(conn.execute("SELECT name, fid FROM squares"))
            conn.executemany(
                "INSERT INTO idx_squares_geom VALUES (?, ?, ?, ?, ?)",
                [(fids[name], g.bounds[0], g.bounds[2], g.bounds[1], g.bounds[3])
                 for name, g in zip(SQUARE_NAMES, squares, strict=True)],
            )
            conn.commit()
    return path


def test_sql_in_list_quotes_text_and_leaves_integers_bare():
    """
    Integers, numpy's among them, are written bare, and text is quoted, with its quotes doubled.

    pyogrio's where filter is plain SQL with no parameters, so an ID such as
    O'Brien would otherwise end the string early and break the query.
    """
    assert _sql_in_list([1, np.int64(2), "A", "O'Brien"]) == "1,2,'A','O''Brien'"


@pytest.mark.parametrize(("point", "search_dist_km"), [
    (Point(1.5, 0.5), None),  # inside O'Brien's square
    (Point(1.5, 1.01), 5),  # 1.1 km north of it, found by the nearest-feature search
])
def test_lookup_with_the_rtree_returns_a_text_id_with_a_quote(tmp_path, point, search_dist_km):
    """
    Through the R*Tree, the lookup finds a feature whose ID has a single quote in it.

    The candidates' IDs go into the SQL that reads their geometries, in both
    the containment and the nearest-feature searches.
    """
    db = _write_squares(tmp_path / "squares.gpkg", with_rtree=True)

    with closing(sqlite3.connect(db)) as conn:
        assert _get_rtree_table(conn, "squares", "geom") == "idx_squares_geom"
        found = _point_in_polygon_analysis(conn, point, table="squares", geom_col="geom", id_col="name",
                                           search_dist_km=search_dist_km)

    assert found == "O'Brien"


def test_lookup_without_an_index_reads_the_table_and_warns_past_the_threshold(tmp_path):
    """
    Without an R*Tree, the lookup reads the whole table, and warns when it has more rows than scan_threshold.

    The answers are the same as with the index, for containment and for the
    nearest-feature search, only slower on a big table.
    """
    db = _write_squares(tmp_path / "squares.gpkg", with_rtree=False)

    with closing(sqlite3.connect(db)) as conn:
        assert _get_rtree_table(conn, "squares", "geom") is None
        with pytest.warns(UserWarning, match=r"No spatial index found on 'squares' \(3 rows\)"):
            found = _point_in_polygon_analysis(conn, Point(2.5, 0.5), table="squares", geom_col="geom",
                                               id_col="name", scan_threshold=2)
        assert found == "C"

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            nearest = _point_in_polygon_analysis(conn, Point(0.5, -0.01), table="squares", geom_col="geom",
                                                 id_col="name", scan_threshold=3, search_dist_km=5)
        assert nearest == "A"


def test_lookup_rejects_an_in_memory_database():
    """
    An in-memory database is a RuntimeError, not a wrong answer.

    GDAL reads the features from the database file, and an in-memory
    database has none.
    """
    with closing(sqlite3.connect(":memory:")) as conn:
        with pytest.raises(RuntimeError, match="requires a file-backed database"):
            _find_with_geopandas(conn, Point(0.5, 0.5), "squares", "geom", "name", scan_threshold=10)
