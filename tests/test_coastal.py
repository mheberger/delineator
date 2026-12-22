"""
Tests for coastal unit catchments, on the bundled Iceland data.

Coastal unit catchments are MERIT-Basins' "coastal hillslopes": the strips of
land, and the small islands, that drain straight to the sea along streams
smaller than the 25 km² reach threshold. So they have no river reach, nothing
drains into them, and delineating from a point in one must never return a
river. Their COMIDs have a 9 as the third digit. Iceland (megabasin 27) has
356 of them, 27900001 to 27900356.
"""

import logging
import sqlite3
from contextlib import closing
from functools import cache

import geopandas as gpd
import numpy as np
import pytest
from pyproj import Geod
from shapely.geometry import Point

from delineator import delineate, trace_downstream
from delineator.constants import MERIT_REACH_THRESHOLD_KM2
from delineator.core import _find_megabasin
from delineator.data import _find_data_file
from delineator.merit_detailed import _drainage_inside
from delineator.queries import _is_coastal_catchment, get_rivers, get_upstream_comids
from delineator.settings import DelineatorConfig
from delineator.spatial import _point_in_polygon_analysis

# A point in each of five coastal unit catchments around Iceland
COASTAL_POINTS = {
    27900304: (66.20083, -15.65583),  # north-east coast, 18.9 km²
    27900103: (65.14500, -22.10792),  # west coast, 19.0 km²
    27900143: (63.87583, -21.48375),  # south-west coast, 20.2 km²
    27900217: (63.76458, -17.61208),  # south-east coast, 19.8 km²
    27900014: (65.63167, -23.70958),  # north-west coast, 763 km², the largest
}

# The four coastal unit catchments in Iceland that overlap the mouth of a river
# draining more than 25 km², by a cell or two. For each: a point in it within
# 5 km of the mouth, the mouth, and the area in km² of the watershed expected.
RIVER_MOUTHS = {
    27900300: ((66.11916666666666, -17.0125), (66.101667, -16.943333), 8.2),
    27900281: ((64.30069, -15.23174), (64.301667, -15.260833), 20.8),
    27900049: ((65.86265, -22.65315), (65.851667, -22.644167), 18.9),
    27900052: ((66.42736, -22.42346), (66.428333, -22.455), 14.5),
}

# Coastal unit catchments far from the mainland, which the megabasin lookup
# only finds because megabasins.db includes them
JAN_MAYEN = 27900356

# Tolerance for comparing a watershed to its unit catchment, in degrees. The
# watershed is cleaned with a 0.0001-degree buffer.
TOL_DEG = 0.001

_GEOD = Geod(ellps="WGS84")


def _basins_db():
    return _find_data_file("basins27.db", DelineatorConfig())


def _rivers_db():
    return _find_data_file("rivers27.db", DelineatorConfig())


@cache
def _coastal_catchments() -> gpd.GeoDataFrame:
    """Iceland's coastal unit catchments, indexed by COMID."""
    gdf = gpd.read_file(_basins_db(), layer="l0_basins",
                        where="comid BETWEEN 27900000 AND 27999999")
    return gdf.set_index("comid")


def _catchment(comid):
    return _coastal_catchments().loc[comid].geometry


def _distance_km(lat1, lng1, lat2, lng2):
    """
    Distance on the WGS84 ellipsoid. delineator measures snap distances on a
    sphere, which can differ by a few tenths of a percent, so comparisons
    with search_dist allow 1%.
    """
    return _GEOD.inv(lng1, lat1, lng2, lat2)[2] / 1000


# ── The data ─────────────────────────

@pytest.mark.parametrize(
    ("comid", "coastal"),
    [(27900014, True), (11900001, True), (27001383, False), (62000001, False)],
)
def test_is_coastal_catchment(comid, coastal):
    """Coastal unit catchments are the ones with a 9 as the third digit of the COMID."""
    assert _is_coastal_catchment(comid) is coastal


def test_coastal_catchments_drain_to_the_sea_and_nothing_drains_into_them():
    """
    The bundled data has Iceland's 356 coastal unit catchments. Each drains
    straight to the sea (nextdown = 0), none is upstream of another unit
    catchment, and none is part of the nested L1-L4 catchments.
    """
    with closing(sqlite3.connect(_basins_db())) as conn:
        def count(sql):
            return conn.execute(sql).fetchone()[0]

        coastal = "SELECT comid FROM l0_basins WHERE comid BETWEEN 27900000 AND 27999999"
        assert count(f"SELECT count(*) FROM ({coastal})") == 356
        assert count(f"SELECT count(*) FROM l0_basins WHERE comid IN ({coastal}) AND nextdown != 0") == 0
        assert count(f"SELECT count(*) FROM l0_basins WHERE nextdown IN ({coastal})") == 0
        assert count(f"SELECT count(*) FROM catchment_hierarchy WHERE l0_id IN ({coastal})") == 0


def test_rivers_db_has_no_reach_in_a_coastal_catchment():
    """No river reach is in a coastal unit catchment, or flows into or out of one."""
    with closing(sqlite3.connect(_rivers_db())) as conn:
        n = conn.execute(
            """
            SELECT count(*) FROM rivers
            WHERE comid BETWEEN 27900000 AND 27999999
               OR nextdownid BETWEEN 27900000 AND 27999999
               OR up1 BETWEEN 27900000 AND 27999999
               OR up2 BETWEEN 27900000 AND 27999999
               OR up3 BETWEEN 27900000 AND 27999999
               OR up4 BETWEEN 27900000 AND 27999999
            """
        ).fetchone()[0]
    assert n == 0


def test_get_rivers_returns_none_for_every_coastal_catchment():
    """get_rivers() returns no rivers for any of the coastal unit catchments."""
    config = DelineatorConfig()
    comids = _coastal_catchments().index
    assert len(comids) == 356
    for comid in comids:
        assert get_rivers([int(comid)], None, config) is None, comid


@pytest.mark.parametrize("comid", list(COASTAL_POINTS))
def test_upstream_of_a_coastal_catchment_is_only_itself(comid):
    """The upstream query for a coastal unit catchment finds nothing but the catchment itself."""
    with closing(sqlite3.connect(_basins_db())) as conn:
        assert get_upstream_comids(conn, comid) == [comid]


@pytest.mark.parametrize(("comid", "point"), COASTAL_POINTS.items())
def test_point_in_a_coastal_catchment_is_found_in_it(comid, point):
    """A point in a coastal unit catchment resolves to that catchment, not to a nearby river catchment."""
    lat, lng = point
    with closing(sqlite3.connect(_basins_db())) as conn:
        found = _point_in_polygon_analysis(conn, Point(lng, lat), table="l0_basins",
                                           id_col="comid", search_dist_km=5.0)
    assert found == comid


def test_megabasin_lookup_finds_every_coastal_catchment():
    """
    A point in any of Iceland's coastal unit catchments is found in
    megabasin 27, even on islands far from the mainland such as Jan Mayen.
    megabasins.db only covers them because its outlines include them.
    """
    config = DelineatorConfig()
    points = _coastal_catchments().geometry.representative_point()
    assert JAN_MAYEN in points.index
    missed = [comid for comid, p in points.items() if _find_megabasin(p, config) != 27]
    assert missed == []


# ── delineate() ─────────────────────────

@pytest.mark.parametrize(("comid", "point"), COASTAL_POINTS.items())
def test_delineate_in_a_coastal_catchment_returns_a_watershed_and_no_rivers(comid, point, caplog):
    """
    With the default settings, delineating from a coastal unit catchment
    returns a watershed inside that catchment, and no rivers.

    No stream in a coastal catchment drains the default stream threshold
    (25 km²), so the outlet snaps to the cell with the largest drainage area
    within search_dist instead, with a warning that says so.
    """
    lat, lng = point
    config = DelineatorConfig(rivers=True)

    with caplog.at_level(logging.WARNING):
        watershed, rivers, outlets = delineate(lat, lng, config)

    assert watershed is not None
    assert rivers is None
    assert "coastal unit catchment" in caplog.text

    catchment = _catchment(comid)
    assert watershed.geometry.iloc[0].within(catchment.buffer(TOL_DEG))
    assert 0 < watershed["area_km2"].iloc[0] < MERIT_REACH_THRESHOLD_KM2

    assert outlets["type"].tolist() == ["requested", "snapped"]
    snapped = outlets.geometry.iloc[1]
    assert catchment.buffer(TOL_DEG).contains(snapped)
    assert _distance_km(lat, lng, snapped.y, snapped.x) <= config.search_dist * 1.01


@pytest.mark.parametrize("search_dist", [1.0, 2.5])
def test_coastal_snap_stays_within_search_dist(search_dist):
    """
    The outlet never snaps farther than search_dist, and a larger search
    distance can only find a cell that drains as much or more.
    """
    lat, lng = COASTAL_POINTS[27900014]

    near, _, near_outlets = delineate(lat, lng, DelineatorConfig(search_dist=search_dist, rivers=False))
    far, _, _ = delineate(lat, lng, DelineatorConfig(search_dist=5.0, rivers=False))

    snapped = near_outlets.geometry.iloc[1]
    assert _distance_km(lat, lng, snapped.y, snapped.x) <= search_dist * 1.01
    assert near["area_km2"].iloc[0] <= far["area_km2"].iloc[0]


def test_delineate_in_a_coastal_catchment_with_a_low_threshold_snaps_as_usual(caplog):
    """
    When a coastal catchment has a stream that drains stream_threshold_km2
    within search_dist, the outlet snaps to it as usual, with no warning.
    """
    lat, lng = COASTAL_POINTS[27900103]

    with caplog.at_level(logging.WARNING):
        watershed, rivers, _ = delineate(lat, lng, DelineatorConfig(stream_threshold_km2=1.0, rivers=True))

    assert watershed is not None
    assert rivers is None
    assert watershed["area_km2"].iloc[0] >= 1.0
    assert "coastal unit catchment" not in caplog.text


@pytest.mark.parametrize(("comid", "point", "mouth", "area"),
                         [(comid, *values) for comid, values in RIVER_MOUTHS.items()])
def test_coastal_outlet_does_not_snap_to_a_neighboring_river_mouth(comid, point, mouth, area, caplog):
    """
    Where a coastal unit catchment overlaps the mouth of the river next to it,
    the outlet doesn't snap to that cell. The accumulation raster gives it the
    whole river's drainage, but none of that is inside the coastal catchment,
    so the watershed used to be only the cell itself: 0.0 km².
    """
    lat, lng = point

    with caplog.at_level(logging.WARNING):
        watershed, rivers, outlets = delineate(lat, lng, DelineatorConfig(rivers=True))

    assert watershed["area_km2"].iloc[0] == pytest.approx(area, abs=0.15)
    assert rivers is None
    assert "coastal unit catchment" in caplog.text

    catchment = _catchment(comid)
    assert watershed.geometry.iloc[0].within(catchment.buffer(TOL_DEG))
    snapped = outlets.geometry.iloc[1]
    assert catchment.contains(snapped)
    assert _distance_km(*mouth, snapped.y, snapped.x) > 1
    assert _distance_km(lat, lng, snapped.y, snapped.x) <= DelineatorConfig().search_dist * 1.01


def test_coastal_outlet_near_a_river_mouth_snaps_to_a_stream_inside_the_catchment():
    """With a lower stream threshold, too, only what drains from inside the coastal catchment counts."""
    (lat, lng), mouth, _ = RIVER_MOUTHS[27900300]

    watershed, _, outlets = delineate(lat, lng, DelineatorConfig(stream_threshold_km2=5.0))

    assert watershed["area_km2"].iloc[0] >= 5.0
    snapped = outlets.geometry.iloc[1]
    assert _distance_km(*mouth, snapped.y, snapped.x) > 1


def test_outlet_at_a_shared_river_mouth_gets_the_river():
    """A point on the river mouth itself, inside both polygons, gets the river's watershed."""
    _, mouth, _ = RIVER_MOUTHS[27900300]

    watershed, _, _ = delineate(*mouth)

    assert watershed["area_km2"].iloc[0] == pytest.approx(37.7, abs=0.15)


@pytest.mark.parametrize(
    ("fdir", "acc", "expected"),
    [
        # A stream flowing east to its mouth, all of it inside
        ([1, 1, 1, 0], [1, 2, 3, 4], [1, 2, 3, 4]),
        # 100 cells flow in from outside at the second cell
        ([1, 1, 1, 0], [1, 102, 103, 104], [1, 2, 3, 4]),
        # Only the mouth is inside
        ([0, 0, 0, 0], [0, 0, 0, 104], [0, 0, 0, 1]),
        # The stream leaves the catchment at the second cell and comes back
        ([1, 0, 1, 0], [1, 0, 3, 4], [1, 0, 1, 2]),
    ],
)
def test_drainage_inside_counts_only_cells_inside(fdir, acc, expected):
    """_drainage_inside() leaves out what flows in from outside, in every cell downstream too."""
    drainage = _drainage_inside(np.array([fdir]), np.array([acc]))
    assert drainage.tolist() == [expected]


def test_delineate_in_a_coastal_catchment_without_snapping():
    """With snapping off, the watershed drains to the cell at the requested point, and there are no rivers."""
    lat, lng = COASTAL_POINTS[27900217]

    watershed, rivers, outlets = delineate(lat, lng, DelineatorConfig(snapping=False, rivers=True))

    assert watershed is not None
    assert rivers is None
    snapped = outlets.geometry.iloc[1]
    assert _distance_km(lat, lng, snapped.y, snapped.x) < 0.1


@pytest.mark.parametrize(("comid", "point"), COASTAL_POINTS.items())
def test_delineate_low_res_in_a_coastal_catchment_returns_the_whole_catchment(comid, point):
    """
    In low-res mode, the watershed of a point in a coastal unit catchment is
    the whole catchment, with its area, and there are no rivers. Before, it
    returned None, as it did for every unit catchment with nothing upstream.
    """
    lat, lng = point
    config = DelineatorConfig(high_res=False, rivers=True, fill=False)

    watershed, rivers, outlets = delineate(lat, lng, config)

    assert watershed is not None
    assert rivers is None
    assert outlets["type"].tolist() == ["requested"]
    expected_area = _coastal_catchments().loc[comid, "area_km2"]
    assert watershed["area_km2"].iloc[0] == pytest.approx(expected_area, rel=0.01)
    assert watershed.geometry.iloc[0].symmetric_difference(_catchment(comid)).area < 1e-6


def test_delineate_never_returns_rivers_in_a_coastal_catchment():
    """
    Delineating from a point in each of 36 coastal unit catchments, every
    tenth one around Iceland, returns a watershed and never a river. Low-res
    mode keeps this fast; get_rivers() is checked for all 356 above.
    """
    config = DelineatorConfig(high_res=False, rivers=True, fill=False, calc_area=False, outlets=False)
    sample = _coastal_catchments().iloc[::10]
    assert len(sample) == 36

    for comid, row in sample.iterrows():
        p = row.geometry.representative_point()
        watershed, rivers, _ = delineate(p.y, p.x, config)
        assert watershed is not None, comid
        assert rivers is None, comid


# ── trace_downstream() ─────────────────────────

@pytest.mark.parametrize(("comid", "point"), COASTAL_POINTS.items())
def test_trace_downstream_from_a_coastal_catchment_never_reaches_a_river(comid, point):
    """From a coastal unit catchment, the flow path runs on the raster straight to the sea, with no river reach."""
    path = trace_downstream(*point)

    assert path is not None
    assert path["type"].tolist() == ["raster"]
    assert path["comid"].iloc[0] == comid
    assert path["uparea"].iloc[0] < MERIT_REACH_THRESHOLD_KM2


def test_trace_downstream_low_res_from_a_coastal_catchment_returns_none(caplog):
    """In low-res mode there is no raster path, and a coastal catchment has no reach to start from."""
    with caplog.at_level(logging.WARNING):
        path = trace_downstream(*COASTAL_POINTS[27900014], DelineatorConfig(high_res=False))

    assert path is None
    assert "Coastal unit catchments have no river reach" in caplog.text
    assert "No river reach" not in caplog.text
