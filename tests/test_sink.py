"""
Tests for sink catchments, the unit catchments added in data v4 at inland sinks.

Where two or more river reaches end in the same inland sink, MERIT-Basins
has no unit catchment for the sink cell and the slopes that drain straight
into it. Data v4 adds one for each such gap (COMID with an 8 as the third
digit, nextdown 0), and the unit catchments of the reaches that end in the
sink drain into it. So a sink catchment has upstream catchments but no river
reach of its own.

Iceland, the bundled data, has no inland sinks. These tests use a made-up
sink catchment COMID with Iceland's reaches, and small synthetic databases.
"""

import logging
import sqlite3
from contextlib import closing

import pytest
from shapely.geometry import Point, box

from delineator import core, delineate, trace_downstream
from delineator.data import _find_data_file
from delineator.queries import (_is_coastal_catchment, _is_sink_catchment,
                                get_home_unit_catchment_geom_and_area, get_rivers,
                                get_upstream_area, get_upstream_comids)
from delineator.settings import DelineatorConfig
from delineator.spatial import _point_in_polygon_analysis
from delineator.util import _get_polygon_area

# A sink catchment COMID in Iceland's megabasin. No such catchment exists.
FAKE_SINK = 27800001

# The outlet used in test_core, on a river with upstream unit catchments
OUTLET = (64.71072, -21.60337)


@pytest.mark.parametrize(
    ("comid", "sink"),
    [(77800001, True), (27899999, True), (27000798, False), (15100001, False), (27900014, False)],
)
def test_is_sink_catchment(comid, sink):
    """Sink catchments, and only they, have an 8 as the third digit of their COMID."""
    assert _is_sink_catchment(comid) is sink
    if sink:
        assert not _is_coastal_catchment(comid)


def _iceland_upstream():
    """The unit catchments upstream of OUTLET, the home catchment first."""
    config = DelineatorConfig()
    with closing(sqlite3.connect(_find_data_file("basins27.db", config))) as conn:
        home = _point_in_polygon_analysis(conn, Point(OUTLET[1], OUTLET[0]), table="l0_basins",
                                          id_col="comid", search_dist_km=None)
        return get_upstream_comids(conn, home)


def test_get_rivers_below_a_sink_catchment_counts_orders_from_the_largest_inflow():
    """
    With a sink catchment as the home, get_rivers returns the upstream reaches, unclipped.

    The sink catchment has no reach, so the stream orders count down from the
    largest reach in the watershed. Here that is the reach that would have
    been the home reach, so the result matches get_rivers for it. The split
    polygon belongs to the sink catchment, so no reach is clipped to it.
    """
    config = DelineatorConfig()
    upstream = _iceland_upstream()
    expected = get_rivers(upstream, None, config)

    far_away = box(0, 0, 0.001, 0.001)
    rivers = get_rivers([FAKE_SINK] + upstream, far_away, config)

    assert rivers is not None
    assert sorted(rivers["comid"]) == sorted(expected["comid"])
    by_comid = expected.set_index("comid").geometry
    for comid, geom in zip(rivers["comid"], rivers.geometry, strict=True):
        assert geom.equals(by_comid[comid])


def test_get_rivers_returns_none_for_a_sink_catchment_alone():
    """Off its sink (nothing upstream drains to the outlet), a sink catchment has no rivers."""
    assert get_rivers([FAKE_SINK], None, DelineatorConfig()) is None


def _synthetic_megabasin_77(tmp_path, sink_area, inflows, reaches):
    """
    A data folder with tiny basins77.db and rivers77.db: one sink catchment
    with the given inflows, and the given reaches with their upstream areas.
    """
    with closing(sqlite3.connect(tmp_path / "basins77.db")) as conn:
        conn.execute("CREATE TABLE l0_basins (comid INTEGER, area_km2 REAL, nextdown INTEGER)")
        conn.execute("INSERT INTO l0_basins VALUES (?, ?, 0)", (77800001, sink_area))
        conn.executemany("INSERT INTO l0_basins VALUES (?, 1.0, 77800001)", [(c,) for c in inflows])
        conn.commit()
    with closing(sqlite3.connect(tmp_path / "rivers77.db")) as conn:
        conn.execute("CREATE TABLE rivers (comid INTEGER PRIMARY KEY, uparea REAL)")
        conn.executemany("INSERT INTO rivers VALUES (?, ?)", reaches.items())
        conn.commit()
    return DelineatorConfig(data_dir=tmp_path, auto_download=False)


def test_upstream_area_of_a_sink_catchment_adds_the_reaches_that_end_in_it(tmp_path):
    """A sink catchment drains its own area plus the upstream area of each reach ending in it."""
    config = _synthetic_megabasin_77(tmp_path, sink_area=16.1, inflows=[77014186, 77013699],
                                     reaches={77014186: 3038.56, 77013699: 705.35, 77000001: 99.0})

    assert get_upstream_area(77800001, config) == pytest.approx(16.1 + 3038.56 + 705.35)


def test_upstream_area_of_a_closed_basin_is_its_own_area(tmp_path):
    """A sink catchment that no reach ends in, a small closed basin, drains only itself."""
    config = _synthetic_megabasin_77(tmp_path, sink_area=13.3, inflows=[], reaches={77000001: 99.0})

    assert get_upstream_area(77800001, config) == pytest.approx(13.3)


def test_upstream_area_of_a_sink_catchment_is_unknown_if_a_reach_is_missing(tmp_path, caplog):
    """If a reach that ends in the sink is missing from the river database, the area is unknown."""
    config = _synthetic_megabasin_77(tmp_path, sink_area=16.1, inflows=[77014186, 77013699],
                                     reaches={77014186: 3038.56})

    with caplog.at_level(logging.WARNING, logger="delineator.queries"):
        assert get_upstream_area(77800001, config) is None
    assert "upstream area is unknown" in caplog.text


def _patch_unit_catchment_lookup(monkeypatch, comids):
    """Make core's unit catchment lookups return these COMIDs in turn; the megabasin lookup is real."""
    real = core._point_in_polygon_analysis
    found = iter(comids)

    def lookup(conn, point, table="l0_basins", *args, **kwargs):
        if table != "l0_basins":
            return real(conn, point, table, *args, **kwargs)
        return next(found)

    monkeypatch.setattr(core, "_point_in_polygon_analysis", lookup)


def test_raster_walk_finds_no_reach_in_a_sink_catchment(monkeypatch):
    """
    A sink catchment has no reach of its own, so the raster walk never stops on one there.

    The walk asks core._CatchmentReaches for the reach of each cell's unit
    catchment. For a sink catchment there is none, without a look in the
    river database, so the walk goes on to the inland sink, where the reaches
    end.
    """
    _patch_unit_catchment_lookup(monkeypatch, [FAKE_SINK])
    monkeypatch.setattr(core, "get_home_unit_catchment_geom_and_area",
                        lambda *args: (Point(-21.6, 64.7).buffer(0.1), 100.0))
    monkeypatch.setattr(core, "get_reach_geometry", lambda *args: pytest.fail("looked for a reach"))
    catchment_reach = core._CatchmentReaches(None, None, DelineatorConfig())

    assert catchment_reach(-21.60, 64.70) is None
    assert catchment_reach.comid == FAKE_SINK
    # A second cell in the same catchment needs no second lookup
    assert catchment_reach(-21.61, 64.71) is None


def test_trace_downstream_ends_at_the_sink_when_the_raster_walk_does(monkeypatch):
    """
    When the raster walk ends at an inland sink, the path is the raster segment alone.

    The sink catchment where the reaches end has no reach to follow from there.
    """
    coords = [(-21.60, 64.70), (-21.61, 64.71), (-21.62, 64.71)]
    monkeypatch.setattr(core, "_trace_flow_path",
                        lambda *args, **kwargs: (list(coords), 3765.4, False))
    _patch_unit_catchment_lookup(monkeypatch, [27000798])

    path = trace_downstream(64.70, -21.60)

    assert path is not None
    assert path["type"].tolist() == ["raster"]
    assert path["comid"].tolist() == [27000798]
    assert path["uparea"].iloc[0] == pytest.approx(3765.4)
    assert list(path.geometry.iloc[0].coords) == coords


@pytest.mark.parametrize(("raster_uparea", "expected"), [(3765.4, 4100.0), (12.3, 12.3)])
def test_trace_downstream_takes_a_sinks_drainage_area_from_the_river_database(monkeypatch, raster_uparea, expected):
    """
    In a sink that reaches flow into, uparea is the sum from the river database, not the raster's estimate.

    The raster gives a pixel count, which times the area of one pixel is off
    for a basin that spans many latitudes. A small closed basin, which drains
    less than the 25 km² where a reach starts, has none, and keeps the raster's.
    """
    def walk_to_the_sink(megabasin, lat, lng, config, catchment_reach):
        catchment_reach.comid = FAKE_SINK
        return [(-21.60, 64.70), (-21.61, 64.71)], raster_uparea, False

    monkeypatch.setattr(core, "_trace_flow_path", walk_to_the_sink)
    monkeypatch.setattr(core, "get_upstream_area", lambda comid, config: {FAKE_SINK: 4100.0}[comid])
    _patch_unit_catchment_lookup(monkeypatch, [27000798])

    path = trace_downstream(64.70, -21.60)

    assert path["type"].tolist() == ["raster"]
    assert path["uparea"].iloc[0] == pytest.approx(expected)


def test_trace_downstream_low_res_from_a_sink_catchment_returns_none(monkeypatch, caplog):
    """A sink catchment has no reach to start a low-res path on."""
    _patch_unit_catchment_lookup(monkeypatch, [FAKE_SINK])

    with caplog.at_level(logging.WARNING, logger="delineator.core"):
        assert trace_downstream(*OUTLET, DelineatorConfig(high_res=False)) is None
    assert "Sink unit catchments have no river reach" in caplog.text


# ── delineate() from a real sink catchment (downloads data) ───

# Sink catchment 76800001, on Hispaniola in megabasin 76, 0.33 km².
# Two reaches end in its sink; their upstream areas, in km²:
SINK_76 = 76800001
SINK_76_AREA = 0.33
SINK_76_INFLOWS = {76003477: 703.74, 76003647: 223.13}
SINK_76_POINT = (18.56333, -71.98792)  # inside the sink catchment


@pytest.mark.network
@pytest.mark.parametrize("high_res", [True, False])
def test_delineate_from_a_sink_catchment_returns_everything_that_drains_into_it(high_res):
    """
    delineate() from a sink catchment returns it and the catchments of the reaches that end in it.

    Iceland, the bundled data, has no sinks, so this uses megabasin 76, whose
    four data files (about 95 MB) download into the default data directory
    on the first run. It is skipped unless you run `pytest -m network`.

    A sink catchment has no reach of its own. In high-res mode the outlet
    snaps to the sink cell, which drains both reaches; the watershed must not
    be just the 0.33 km² sink catchment. The rivers are the reaches upstream,
    with stream orders counted from the larger inflow (order 3).
    """
    config = DelineatorConfig(high_res=high_res)

    watershed, rivers, outlets = delineate(*SINK_76_POINT, config)

    assert watershed is not None
    expected_area = SINK_76_AREA + sum(SINK_76_INFLOWS.values())
    assert watershed["area_km2"].iloc[0] == pytest.approx(expected_area, abs=0.1)
    assert _get_polygon_area(watershed.geometry.iloc[0]) == pytest.approx(expected_area, abs=0.5)

    assert set(SINK_76_INFLOWS) <= set(rivers["comid"])
    assert rivers["sorder"].max() == 3

    if high_res:
        sink_polygon, _ = get_home_unit_catchment_geom_and_area(
            _find_data_file("basins76.db", config), SINK_76)
        snapped = outlets.loc[outlets["type"] == "snapped"].geometry.iloc[0]
        assert sink_polygon.contains(snapped)
