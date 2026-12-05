"""
Tests for tracing the flow path downstream from a point: the raster walk
(merit_detailed._trace_flow_path), the reach query
(queries.get_downstream_comids) and core.trace_downstream, all on the
bundled Iceland data.
"""

import logging
import sqlite3
from contextlib import closing
from itertools import pairwise

import geopandas as gpd
import pandas as pd
import pytest
import rasterio
from shapely.geometry import Point

from delineator import trace_downstream, write_outputs
from delineator.constants import FDIR_RIVER_MOUTH, MERIT_REACH_THRESHOLD_KM2
from delineator.data import _find_data_file
from delineator.merit_detailed import _trace_flow_path
from delineator.queries import get_downstream_comids
from delineator.settings import DelineatorConfig

# Nordhura River at Stekkur. The point is 0.3 km off the river: its flow
# path crosses five raster cells, the last of them on the reach.
STEKKUR = (64.71072, -21.60337)

# A hillside 3 km from the nearest river reach
HILLSIDE = (64.75, -21.45)

# On a short slope that drains straight into the sea, in the coastal unit
# catchment 27900306
SEASIDE = (66.25687, -15.20647)

# Offshore, more than search_dist (5 km) from land
OFFSHORE = (64.5, -24.5)

# 4 km offshore in Breidafjordur. The nearest land cell is on the shore and
# drains straight into the sea.
NEAR_SHORE = (65.0, -22.9)

# The pixel size of the MERIT rasters, 3 arcseconds
PIXEL_DEG = 1 / 1200


def _rivers_db():
    return _find_data_file("rivers27.db", DelineatorConfig())


def _nextdownid(comid):
    with closing(sqlite3.connect(_rivers_db())) as conn:
        return conn.execute("SELECT nextdownid FROM rivers WHERE comid = ?", (comid,)).fetchone()[0]


# ── get_downstream_comids ─────────────────────────

def test_get_downstream_comids_follows_nextdownid_to_the_mouth():
    """
    get_downstream_comids() lists the reaches in flow order, ending at the river mouth.

    Each reach's nextdownid must be the next reach in the list, and the last
    reach's nextdownid must be 0.
    """
    with closing(sqlite3.connect(_rivers_db())) as conn:
        comids = get_downstream_comids(conn, 27000798)

    assert comids == [27000798, 27000780, 27000744, 27000705]
    for upper, lower in pairwise(comids):
        assert _nextdownid(upper) == lower
    assert _nextdownid(comids[-1]) == 0


def test_get_downstream_comids_returns_empty_list_for_unknown_comid():
    """get_downstream_comids() returns [] for a COMID that is not in the rivers table."""
    with closing(sqlite3.connect(_rivers_db())) as conn:
        assert get_downstream_comids(conn, 27999999) == []


# ── _trace_flow_path ──────────────────────────────

def test_trace_flow_path_stops_at_the_first_cell_on_a_reach():
    """
    The raster walk steps from cell to neighboring cell and stops at the first one that drains 25 km² or more.

    The path starts at the point itself, then visits cell centers. Each step
    moves one cell, to one of the eight neighbors.
    """
    coords, uparea_km2, on_reach = _trace_flow_path(27, *STEKKUR, DelineatorConfig())

    assert on_reach is True
    assert uparea_km2 >= MERIT_REACH_THRESHOLD_KM2
    assert coords[0] == (STEKKUR[1], STEKKUR[0])
    assert len(coords) == 6
    for (x1, y1), (x2, y2) in pairwise(coords[1:]):
        assert 0 < max(abs(x2 - x1), abs(y2 - y1)) <= PIXEL_DEG * 1.0001


def test_trace_flow_path_ends_at_a_river_mouth():
    """
    From a slope that drains straight into the sea, the walk ends on a river mouth cell, not on a reach.
    """
    coords, uparea_km2, on_reach = _trace_flow_path(27, *SEASIDE, DelineatorConfig())

    assert on_reach is False
    assert uparea_km2 < MERIT_REACH_THRESHOLD_KM2
    with rasterio.open(_find_data_file("flowdir27.tif", DelineatorConfig())) as src:
        last_x, last_y = coords[-1]
        assert next(src.sample([(last_x, last_y)]))[0] == FDIR_RIVER_MOUTH


def test_trace_flow_path_returns_none_far_offshore(caplog):
    """With no land within search_dist of the point, the walk returns None and says why."""
    with caplog.at_level(logging.WARNING):
        assert _trace_flow_path(27, *OFFSHORE, DelineatorConfig()) is None
    assert "No land in the flow direction raster" in caplog.text


# ── trace_downstream ──────────────────────────────

def _assert_continuous(path_gdf):
    """Each segment starts where the previous one ends."""
    for upper, lower in pairwise(path_gdf.geometry):
        assert Point(upper.coords[-1]).distance(Point(lower.coords[0])) < 1e-9


def test_trace_downstream_follows_the_raster_then_the_reaches_to_the_mouth():
    """
    The path starts at the point, crosses the raster to the river, then follows the reaches to the sea.

    The first row is the raster segment. The rest are the reaches from
    get_downstream_comids, in order, the last at the river mouth. The
    segments meet end to end, each line drawn in the direction of flow, and
    dist_km adds up the segment lengths.
    """
    path = trace_downstream(*STEKKUR)

    assert path is not None
    assert path.crs == "EPSG:4326"
    assert list(path.columns) == ["type", "comid", "lengthkm", "dist_km", "uparea", "sorder", "geometry"]
    assert path["type"].tolist() == ["raster", "reach", "reach", "reach", "reach"]
    assert path["comid"].tolist() == [27000798, 27000798, 27000780, 27000744, 27000705]
    assert path.geometry.iloc[0].coords[0] == (STEKKUR[1], STEKKUR[0])
    _assert_continuous(path)

    # Flow runs downhill into ever larger drainage areas
    assert path["uparea"].is_monotonic_increasing
    assert path["dist_km"].is_monotonic_increasing
    assert path["dist_km"].iloc[-1] == pytest.approx(path["lengthkm"].sum(), abs=0.05)
    assert pd.isna(path["sorder"].iloc[0])
    assert path["sorder"].iloc[1:].min() >= 1


def test_trace_downstream_cuts_the_first_reach_where_the_raster_joins_it():
    """
    The first reach starts where the raster segment joins it, so it is shorter than the whole reach.

    From a hillside 3 km from the river, the raster segment is long, and it
    joins its reach partway down. The low-res path starts at the top of the
    same reach, so its first reach is the whole reach.
    """
    high_res = trace_downstream(*HILLSIDE)
    low_res = trace_downstream(*HILLSIDE, DelineatorConfig(high_res=False))

    assert high_res["type"].iloc[0] == "raster"
    assert high_res["lengthkm"].iloc[0] > 2
    _assert_continuous(high_res)

    assert "raster" not in low_res["type"].tolist()
    assert low_res["comid"].tolist() == high_res["comid"].tolist()[1:]
    assert high_res["lengthkm"].iloc[1] < low_res["lengthkm"].iloc[0]
    # Below the first reach, the two paths are the same
    assert high_res["lengthkm"].tolist()[2:] == low_res["lengthkm"].tolist()[1:]
    _assert_continuous(low_res)


def test_trace_downstream_from_a_river_cell_starts_on_the_reach():
    """
    From a point in a cell on a river reach, the path is all reaches, starting at the cell's center.

    The point is 10 m from a vertex in the middle of reach 27000798. Reach
    vertices are cell centers, so the path starts at that vertex, with no
    raster stub from the point to the center of its own cell.
    """
    reach = gpd.read_file(_rivers_db(), sql="SELECT comid, geometry FROM rivers WHERE comid = 27000798")
    vertices = list(reach.geometry.iloc[0].coords)
    x, y = vertices[len(vertices) // 2]

    path = trace_downstream(y + 0.0001, x + 0.0001)

    assert set(path["type"]) == {"reach"}
    assert path["comid"].iloc[0] == 27000798
    assert path.geometry.iloc[0].coords[0] == pytest.approx((x, y))
    _assert_continuous(path)


def test_trace_downstream_from_a_seaside_slope_is_only_the_raster_segment():
    """A point whose flow reaches the sea before any river gives a single raster segment."""
    path = trace_downstream(*SEASIDE)

    assert path is not None
    assert path["type"].tolist() == ["raster"]
    assert path["uparea"].iloc[0] < MERIT_REACH_THRESHOLD_KM2


@pytest.mark.parametrize(
    ("point", "message"),
    [
        ((999.0, 999.0), "Invalid coordinates"),
        (OFFSHORE, "not in any megabasin"),
        (NEAR_SHORE, "flows straight into the sea"),
    ],
)
def test_trace_downstream_returns_none_when_there_is_no_path(point, message, caplog):
    """
    trace_downstream() logs a warning and returns None, rather than raising, when there is no path to trace.
    """
    with caplog.at_level(logging.WARNING):
        assert trace_downstream(*point) is None
    assert message in caplog.text


def test_trace_downstream_from_a_river_mouth_center_rounded_to_6_decimals_has_no_path(caplog):
    """
    From a point a fraction of a micro-degree from the center of a river mouth cell, there is no path.

    The point is the mouth cell's center rounded to 6 decimals, as in the
    outputs. The stub from it to the center is shorter than that rounding,
    and the coordinates were rounded at the end, so trace_downstream()
    returned it as a LINESTRING EMPTY, which the web app can't zoom to. It now
    says there is no path, as it does from the center itself.
    """
    coords, _, _ = _trace_flow_path(27, *SEASIDE, DelineatorConfig())
    x, y = coords[-1]
    lat, lng = round(y, 6), round(x, 6)
    assert (lng, lat) != (x, y)

    with caplog.at_level(logging.WARNING):
        assert trace_downstream(lat, lng) is None
    assert "flows straight into the sea" in caplog.text

    # Without the rounding, the stub is kept
    unrounded = trace_downstream(lat, lng, DelineatorConfig(round_coordinates=False))
    assert unrounded["type"].tolist() == ["raster"]
    assert not unrounded.geometry.iloc[0].is_empty


def test_trace_downstream_simplify_keeps_the_lengths_and_the_joins():
    """
    Simplifying removes vertices but keeps the segment lengths, which are measured first, and the joins.
    """
    plain = trace_downstream(*HILLSIDE)
    simple = trace_downstream(*HILLSIDE, DelineatorConfig(simplify=True))

    assert sum(len(g.coords) for g in simple.geometry) < sum(len(g.coords) for g in plain.geometry)
    assert simple["dist_km"].tolist() == plain["dist_km"].tolist()
    _assert_continuous(simple)


@pytest.mark.parametrize("output_format", ["gpkg", "geojson", "shp"])
def test_write_outputs_writes_the_flowpath_layer(tmp_path, output_format):
    """
    write_outputs() writes a flow path to flowpath_<id>, and the empty stream order of the raster segment survives.

    With no watershed, the GeoPackage is named after the flow path too.
    """
    path = trace_downstream(*STEKKUR)
    config = DelineatorConfig(output_dir=tmp_path, output_format=output_format)

    write_outputs(config=config, id="x", flowpath_gdf=path)

    if output_format == "gpkg":
        assert [p.name for p in tmp_path.iterdir()] == ["flowpath_x.gpkg"]
        result = gpd.read_file(tmp_path / "flowpath_x.gpkg", layer="flowpath")
    else:
        result = gpd.read_file(tmp_path / f"flowpath_x.{output_format}")
    assert result["comid"].tolist() == path["comid"].tolist()
    assert pd.isna(result["sorder"].iloc[0])
    assert result["sorder"].iloc[1:].tolist() == path["sorder"].iloc[1:].tolist()
