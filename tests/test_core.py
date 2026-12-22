import io
import logging
import math
import sqlite3
import subprocess
import sys
import threading
from collections import OrderedDict
from array import array
from contextlib import closing
from pathlib import Path
import pandas as pd
import pytest
import requests
import shapely

import delineator.core
from delineator import merit_detailed
from delineator.data import _find_data_file
from delineator.queries import get_upstream_comids
from delineator.util import _ring_area_km2, write_outputs
from delineator.core import delineate, downloader, trace_downstream
from delineator.settings import DelineatorConfig

TESTS_DIR = Path(__file__).parent


def test_delineate_iceland_returns_watershed(tmp_path):
    """
    Basic smoke test: a known Iceland outlet gives a non-empty watershed with a CRS.

    The outlet is the Nordhura River at Stekkur, run in high-res mode with the
    bundled megabasin 27 data, so it needs no network access.
    """
    config = DelineatorConfig(
        high_res=True,
        output_dir=tmp_path,
        output_format="geojson",
    )

    watershed_gdf, rivers_gdf, outlets_gdf = delineate(
        64.71072,
        -21.60337,
        config,
    )
    assert watershed_gdf is not None
    assert not watershed_gdf.empty
    assert watershed_gdf.crs is not None


def test_delineate_invalid_coordinates_returns_none(tmp_path):
    """
    Out-of-range coordinates return (None, None, None) instead of raising an error.

    999 is not a valid latitude or longitude, so the first validation step of
    delineate() rejects it. delineate() must log a warning and return None for
    all three outputs rather than raise.
    """
    config = DelineatorConfig(
        high_res=True,
        output_dir=tmp_path,
        output_format="geojson",
    )

    watershed_gdf, rivers_gdf, outlets_gdf = delineate(
        999.0,
        999.0,
        config,
    )

    assert watershed_gdf is None
    assert rivers_gdf is None
    assert outlets_gdf is None


def test_write_outputs_creates_file_for_iceland(tmp_path):
    """
    write_outputs() writes a GeoJSON file named with the given id to output_dir.

    Delineates the Nordhura River outlet, then checks that a file whose name
    contains the id ("iceland") and ends in .geojson appears in tmp_path.
    """
    config = DelineatorConfig(
        high_res=True,
        output_dir=tmp_path,
        output_format="geojson",
    )

    watershed_gdf, rivers_gdf, outlets_gdf = delineate(
        64.71072,
        -21.60337,
        config,
    )

    assert watershed_gdf is not None

    write_outputs(
        watershed_gdf,
        rivers_gdf,
        outlets_gdf,
        config,
        id="iceland",
    )

    output_files = list(tmp_path.glob("*iceland*.geojson"))
    assert output_files


def test_iceland_csv_outlets_can_be_delineated(tmp_path):
    """
    Every outlet in tests/iceland_outlets.csv gives a non-empty watershed.

    The CSV holds 23 gauged outlets across Iceland, so this covers a range of
    watershed sizes and locations. It passes no config, so it also checks that
    delineate() works with the defaults.
    """
    df = pd.read_csv(TESTS_DIR / "iceland_outlets.csv")

    for row in df.itertuples(index=False):
        watershed_gdf, rivers_gdf, outlets_gdf = delineate(
            float(row.lat),
            float(row.lng),
        )

        assert watershed_gdf is not None
        assert not watershed_gdf.empty


def test_delineate_reports_area_and_snapped_outlet(tmp_path):
    """
    With default options, the watershed has the expected area, a snapped outlet, rivers and outlet points.

    Checks several defaults at once:
    - the snapped outlet is reported and stays near the requested point
    - the area is within 20% of the published 507 km² for the Nordhura River
      at Stekkur
    - the filled_area column is present
    - rivers are returned
    - the outlet points include both the requested and the snapped location
    """
    config = DelineatorConfig(
        high_res=True,
        output_dir=tmp_path,
        output_format="geojson",
    )

    # Nordhura River at Stekkur; published drainage area is 507 km²
    watershed_gdf, rivers_gdf, outlets_gdf = delineate(
        64.71072,
        -21.60337,
        config,
    )

    assert watershed_gdf is not None
    watershed = watershed_gdf.iloc[0]

    # In high-res mode the outlet is snapped to a nearby stream cell
    assert watershed["outlet_lat"] == pytest.approx(64.71072, abs=0.05)
    assert watershed["outlet_lng"] == pytest.approx(-21.60337, abs=0.05)

    # calc_area and fill are on by default
    assert watershed["area_km2"] == pytest.approx(507, rel=0.2)
    assert "filled_area" in watershed_gdf.columns

    # rivers and outlets are returned by default
    assert rivers_gdf is not None
    assert not rivers_gdf.empty
    assert set(outlets_gdf["type"]) == {"requested", "snapped"}


# A point on a small tributary inside unit catchment 27000373 (93 km²). Its two
# upstream neighbours join the mainstem, not this tributary; the tributary's
# local catchment is about 21.6 km², versus 80.8 km² if the 59.2 km² of
# upstream catchments were wrongly included.
TRIBUTARY_OUTLET = (65.75417, -22.29167)


@pytest.mark.parametrize("snapping, threshold", [(True, 1.0), (False, 25.0)])
def test_delineate_tributary_outlet_excludes_upstream_catchments(tmp_path, snapping, threshold):
    """
    An outlet on a tributary leaves out upstream catchments that only drain into the mainstem.

    Regression test for the bug fixed in 2.2.5. The outlet's home unit catchment
    has two upstream neighbours, but they join the mainstem, not this tributary,
    so the watershed must be about 21.6 km² rather than 80.8 km². There are no
    rivers: the home catchment's reach only touches the tributary's catchment, at
    the pixel corner where the tributary joins it, and before 3.0.0 that point
    came back as a 0 km river. Runs with snapping on (a 1 km² threshold, small
    enough to keep the snapped point on the tributary) and with snapping off (the
    default 25 km² threshold, which then has no effect).
    """
    config = DelineatorConfig(snapping=snapping, stream_threshold_km2=threshold,
                              output_dir=tmp_path)
    watershed_gdf, rivers_gdf, _ = delineate(*TRIBUTARY_OUTLET, config)

    assert watershed_gdf is not None
    assert watershed_gdf.iloc[0]["area_km2"] == pytest.approx(21.6, abs=2)
    assert rivers_gdf is None


def test_delineate_tributary_outlet_does_not_depend_on_pixel_areas(tmp_path, monkeypatch):
    """
    Whether the upstream catchments drain to an outlet doesn't depend on the computed drainage area.

    Regression test for a bug in 3.0.0. Near the equator, its pixel areas
    were 0.67% too large, so a tributary draining 24.9 km² appeared to drain
    the 25 km² where MERIT-Basins starts a reach. With the default settings,
    an outlet snapped onto the tributary was taken to be on the reach, and
    the unit catchments upstream were attached across dry land: a
    MultiPolygon of 465 km² in Borneo (COMID 52015817) instead of 24.9 km².
    Making every pixel 20% larger does the same to the 21.6 km² tributary
    here. The watershed must still be the tributary's alone.
    """
    real_pixel_area = merit_detailed.pixel_area
    monkeypatch.setattr(merit_detailed, "pixel_area", lambda *args: 1.2 * real_pixel_area(*args))

    watershed_gdf, _, outlets_gdf = delineate(*TRIBUTARY_OUTLET, DelineatorConfig(output_dir=tmp_path))

    # The outlet snapped onto the tributary, its own cell
    snapped = outlets_gdf[outlets_gdf["type"] == "snapped"].geometry.iloc[0]
    assert snapped.distance(shapely.Point(TRIBUTARY_OUTLET[1], TRIBUTARY_OUTLET[0])) < 1 / 1200
    assert watershed_gdf.iloc[0]["area_km2"] == pytest.approx(21.6, abs=2)
    # In one piece: a cell joined only at a corner is a part of its own, but it touches the rest
    parts = shapely.get_parts(watershed_gdf.geometry.iloc[0])
    largest = max(parts, key=lambda part: part.area)
    assert all(part.distance(largest) < 1e-9 for part in parts)


@pytest.mark.parametrize(("outlet_accum", "split_cells", "has_inflow", "expected"), [
    # Borneo, COMID 52015817: a tributary that drains only its own unit catchment
    (2909, 2909, True, False),
    # Further down the same unit catchment's reach: 51,530 cells flow in from upstream
    (75387, 23857, True, True),
    # A few cells that the rasterized catchment polygon and the flow directions disagree on
    (3000, 2990, True, False),
    # A headwater catchment, where the drainage area decides: 24.9 and 25.0 km²
    (2909, 2909, False, False),
    (2925, 2925, False, True),
])
def test_is_on_mainstem(outlet_accum, split_cells, has_inflow, expected):
    """
    An outlet is on the reach if the unit catchments upstream drain to it, or in a headwater catchment, if it drains 25 km².
    """
    cell_area_km2 = merit_detailed.pixel_area(-0.1, 1 / 1200, 1 / 1200)
    assert merit_detailed._is_on_mainstem(outlet_accum, split_cells, cell_area_km2, has_inflow) is expected


# An outlet on the reach of unit catchment 27001440 (a 46.4 km² watershed). The
# reach steps diagonally through a pixel corner on the split catchment's
# boundary, so clipping it to the split gives a LineString and a stray Point.
PIXEL_CORNER_OUTLET = (64.5084, -18.7351)


def test_delineate_clipped_reach_is_lines_only(tmp_path):
    """
    The clipped outlet reach holds only lines, so the rivers can be written to a shapefile.

    Before 3.0.0, the stray Point came back too, in a GeometryCollection, and
    writing it to a shapefile failed with a DataLayerError.
    """
    config = DelineatorConfig(output_dir=tmp_path, output_format="shp")
    watershed_gdf, rivers_gdf, outlets_gdf = delineate(*PIXEL_CORNER_OUTLET, config)

    assert list(rivers_gdf["comid"]) == [27001440]
    assert list(rivers_gdf.geometry.geom_type) == ["LineString"]
    assert rivers_gdf.iloc[0]["lengthkm"] > 0

    write_outputs(watershed_gdf, rivers_gdf, outlets_gdf, config, id="x")
    assert (tmp_path / "rivers_x.shp").exists()


# Just offshore of east Iceland: outside every unit catchment, about 100 m
# from the coastal unit catchment 27900323, which search_dist matches.
OFFSHORE_OUTLET = (64.5759, -14.5806)


def test_delineate_offshore_outlet_without_snapping_fails(tmp_path, caplog):
    """
    With snapping off, an outlet outside every unit catchment has no watershed.

    search_dist matches the nearest catchment, but the outlet is used as given,
    and outside the catchment the flow directions are masked to 0. Before
    3.0.0, pysheds then returned the outlet's own cell, a one-pixel watershed
    of 0.0 km², without a warning. With snapping on, the outlet moves into
    the catchment and is delineated.
    """
    config = DelineatorConfig(snapping=False, output_dir=tmp_path)
    with caplog.at_level(logging.WARNING):
        result = delineate(*OFFSHORE_OUTLET, config)

    assert result == (None, None, None)
    assert "outside every unit catchment" in caplog.text

    watershed_gdf, _, _ = delineate(*OFFSHORE_OUTLET, DelineatorConfig(output_dir=tmp_path))
    assert watershed_gdf.iloc[0]["area_km2"] > 1


def test_delineate_threshold_above_catchment_drainage_fails_to_snap(tmp_path, caplog):
    """
    A stream threshold larger than anything in the home catchment is not lowered.

    The home unit catchment 27000373 drains about 152 km² at its outlet, so a
    1000 km² threshold leaves no snap targets. Snapping must fail with a warning
    rather than quietly using a smaller threshold.
    """
    config = DelineatorConfig(stream_threshold_km2=1000, output_dir=tmp_path)
    with caplog.at_level(logging.WARNING):
        watershed_gdf, rivers_gdf, outlets_gdf = delineate(*TRIBUTARY_OUTLET, config)

    assert (watershed_gdf, rivers_gdf, outlets_gdf) == (None, None, None)
    assert "No stream cells in the unit catchment" in caplog.text


def test_delineate_mainstem_outlet_keeps_all_upstream_branches(tmp_path):
    """
    An outlet on the mainstem below a confluence includes every upstream branch.

    The outlet is on the reach of 27000015, which both upstream neighbours
    (27000035, 174.8 km², and 27000058, 31.3 km²) drain into, so the watershed
    is about 211.5 km² and the rivers include all three reaches.
    """
    config = DelineatorConfig(output_dir=tmp_path)
    watershed_gdf, rivers_gdf, _ = delineate(66.06333, -15.75833, config)

    assert watershed_gdf.iloc[0]["area_km2"] == pytest.approx(211.5, abs=2)
    assert {27000015, 27000035, 27000058} <= set(rivers_gdf["comid"])


@pytest.mark.parametrize("snapping", [True, False])
def test_delineate_keeps_neighbour_whose_inlet_is_on_the_window_edge(tmp_path, snapping):
    """
    An upstream neighbour whose only inlet pixel is on the raster window's edge is still included.

    Regression test for GitHub issue #13. The only pixel through which 27001625
    drains into 27001458 is in the one-pixel pad around the raster window, where
    the upstream-neighbour test of version 2.2.5 could not see it, so that
    version dropped the branch and reported 746.0 km²; the correct area is
    809.7 km². Runs with snapping both on and off.
    """
    config = DelineatorConfig(snapping=snapping, output_dir=tmp_path)
    watershed_gdf, rivers_gdf, _ = delineate(64.1425, -21.06833333333333, config)

    assert watershed_gdf.iloc[0]["area_km2"] == pytest.approx(809.7, abs=1)
    assert 27001625 in set(rivers_gdf["comid"])


def test_delineate_low_res_returns_watershed_without_snapping(tmp_path):
    """
    Low-res mode builds the watershed from whole unit catchments, with no raster split or snapped outlet.

    Uses the Olfusa River at Selfoss, a large watershed spanning many unit
    catchments. Without the raster step there is no snapped outlet, so the
    outlet_lat/outlet_lng columns are absent and the only outlet point is the
    requested one.
    """
    config = DelineatorConfig(
        high_res=False,
        output_dir=tmp_path,
        output_format="geojson",
    )

    # Olfusa River at Selfoss: a large watershed spanning many unit catchments
    watershed_gdf, rivers_gdf, outlets_gdf = delineate(
        63.93796,
        -21.00666,
        config,
    )

    assert watershed_gdf is not None
    assert not watershed_gdf.empty
    # No raster split in low-res mode, so no snapped outlet is reported
    assert "outlet_lat" not in watershed_gdf.columns
    assert list(outlets_gdf["type"]) == ["requested"]


def test_delineate_low_res_in_a_headwater_catchment_returns_the_whole_catchment():
    """
    Low-res mode works for a unit catchment that nothing drains into.

    Unit catchment 27000018 is a headwater catchment of 38.86 km². Its
    watershed in low-res mode is the whole catchment, with its one river
    reach. Before, delineate() returned None for any unit catchment with
    nothing upstream in low-res mode.
    """
    config = DelineatorConfig(high_res=False, rivers=True, fill=False)

    watershed_gdf, rivers_gdf, outlets_gdf = delineate(65.91083, -15.40083, config)

    assert watershed_gdf is not None
    assert watershed_gdf["area_km2"].iloc[0] == pytest.approx(38.86, rel=0.01)
    assert rivers_gdf["comid"].tolist() == [27000018]
    assert list(outlets_gdf["type"]) == ["requested"]


def test_delineate_simplify_reduces_vertex_count(tmp_path):
    """
    simplify=True gives a watershed boundary with fewer vertices than the default.

    Delineates the same outlet twice, once with simplify off and once with it
    on, and compares the number of vertices in the two polygons.
    """
    detailed_config = DelineatorConfig(
        high_res=True,
        output_dir=tmp_path,
        output_format="geojson",
    )
    simplified_config = DelineatorConfig(
        high_res=True,
        simplify=True,
        output_dir=tmp_path,
        output_format="geojson",
    )

    detailed_gdf, _, _ = delineate(64.71072, -21.60337, detailed_config)
    simplified_gdf, _, _ = delineate(64.71072, -21.60337, simplified_config)

    assert detailed_gdf is not None
    assert simplified_gdf is not None

    detailed_vertices = len(shapely.get_coordinates(detailed_gdf.geometry.iloc[0]))
    simplified_vertices = len(shapely.get_coordinates(simplified_gdf.geometry.iloc[0]))
    assert simplified_vertices < detailed_vertices


def test_delineate_outlet_beyond_snap_distance_returns_none(tmp_path):
    """
    An outlet farther from a stream than search_dist returns (None, None, None).

    search_dist is also the maximum distance the pour point may be snapped. The
    nearest MERIT-Hydro stream cell to the Blanda River gauge at Langamyri is
    about 3 km away, so with search_dist set to 1 km the snap fails and
    delineate() must return None for all three outputs instead of snapping to
    the wrong place.
    """
    config = DelineatorConfig(
        high_res=True,
        search_dist=1.0,  # km
        output_dir=tmp_path,
        output_format="geojson",
    )

    # Blanda River at Langamyri: nearest MERIT-Hydro stream cell is ~3 km away
    watershed_gdf, rivers_gdf, outlets_gdf = delineate(
        65.49006,
        -20.11284,
        config,
    )

    assert watershed_gdf is None
    assert rivers_gdf is None
    assert outlets_gdf is None


def test_delineate_survives_rivers_query_returning_none(tmp_path, monkeypatch):
    """
    delineate() still returns a watershed when get_rivers() finds no rivers.

    get_rivers() returns None when the catchments have no river geometries (for
    example, some coastal catchments). With rivers=True and
    round_coordinates=True (both defaults), delineate() used to crash while
    rounding the river coordinates. The rivers output must be None, and the
    watershed and outlets must still be returned.
    """
    monkeypatch.setattr(delineator.core, "get_rivers", lambda *args: None)

    config = DelineatorConfig(
        rivers=True,
        round_coordinates=True,
        output_dir=tmp_path,
    )

    watershed_gdf, rivers_gdf, outlets_gdf = delineate(
        64.71072,
        -21.60337,
        config,
    )

    assert watershed_gdf is not None
    assert rivers_gdf is None
    assert outlets_gdf is not None


def test_delineate_omits_area_when_upstream_area_unknown(tmp_path, monkeypatch):
    """
    When the upstream area is unknown, the watershed is returned without area columns.

    get_upstream_area() returns None when the rivers database is unavailable.
    The watershed should still be delineated, just without the area_km2 and
    filled_area columns, even though calc_area=True.
    """
    monkeypatch.setattr(delineator.core, "get_upstream_area", lambda *args: None)

    config = DelineatorConfig(
        calc_area=True,
        output_dir=tmp_path,
    )

    watershed_gdf, rivers_gdf, outlets_gdf = delineate(
        64.71072,
        -21.60337,
        config,
    )

    assert watershed_gdf is not None
    assert "area_km2" not in watershed_gdf.columns
    assert "filled_area" not in watershed_gdf.columns


def _hole_areas_km2(geometry):
    """The area of each interior ring of a Polygon or MultiPolygon."""
    return [_ring_area_km2(ring) for part in shapely.get_parts(geometry) for ring in part.interiors]


@pytest.mark.parametrize("options", [{}, {"clean": False}, {"round_coordinates": False}, {"fill_area_max": 0}])
@pytest.mark.parametrize("outlet", [(64.595, -18.65583), (64.75833, -15.8225)])
def test_delineate_fills_a_gap_that_cleaning_or_rounding_closes(outlet, options):
    """
    With fill=True, no small hole is left, even one that is open through a slit of no width.

    At these outlets, a one-pixel gap between unit catchments joins the
    outside through such a slit, so it isn't a hole when the holes are first
    filled. Cleaning or rounding then closes the slit. Up to delineator 3.0.0, the
    watershed came back with a hole of 0.004 km².
    """
    watershed, _, _ = delineate(*outlet, DelineatorConfig(rivers=False, outlets=False, **options))

    geometry = watershed.geometry.iloc[0]
    assert geometry.is_valid
    limit = options.get("fill_area_max", 1.0) or math.inf
    assert [area for area in _hole_areas_km2(geometry) if area <= limit] == []
    assert watershed.crs == "EPSG:4326"


def test_delineate_counts_a_gap_filled_last_in_the_area(monkeypatch):
    """
    area_km2 and filled_area include a gap that becomes a hole, and is filled, only after cleaning.

    The first fill is made to do nothing, so every hole is left to the last one.
    """
    outlet = (64.595, -18.65583)
    config = DelineatorConfig(rivers=False, outlets=False)
    expected, _, _ = delineate(*outlet, config)

    real, calls = delineator.core._close_holes, []

    def skip_first_fill(polygon, area_max_km2):
        calls.append(polygon)
        return polygon if len(calls) == 1 else real(polygon, area_max_km2)

    monkeypatch.setattr(delineator.core, "_close_holes", skip_first_fill)
    watershed, _, _ = delineate(*outlet, config)

    assert len(calls) == 2
    assert len(_hole_areas_km2(calls[1])) > 0
    assert watershed["area_km2"].iloc[0] == pytest.approx(expected["area_km2"].iloc[0], abs=0.11)
    assert watershed["filled_area"].iloc[0] == pytest.approx(expected["filled_area"].iloc[0], abs=0.11)


@pytest.mark.parametrize("damaged", ["basins27.db", "rivers27.db", "flowdir27.tif", "accum27.tif"])
@pytest.mark.parametrize(("function", "failure"), [(delineate, (None, None, None)), (trace_downstream, None)])
def test_a_damaged_data_file_is_a_warning_not_an_exception(tmp_path, caplog, function, failure, damaged):
    """
    A data file that can't be read gives a warning that says so, and None, as the docs promise.

    The file is cut short, as by an interrupted copy into a custom data
    directory. The three others are the bundled ones. Up to delineator 3.0.0, the
    error from sqlite3, pyogrio or rasterio came through, and stopped a
    `delineate --csv` run partway.
    """
    bundled = _find_data_file(damaged, DelineatorConfig())
    with open(bundled, "rb") as src:
        (tmp_path / damaged).write_bytes(src.read(200_000))
    config = DelineatorConfig(data_dir=tmp_path, auto_download=False)

    with caplog.at_level(logging.WARNING, logger="delineator.core"):
        assert function(64.71072, -21.60337, config) == failure

    assert "Could not" in caplog.text
    assert "may be damaged or incomplete" in caplog.text
    assert damaged in caplog.text


@pytest.mark.parametrize(("function", "inner"), [(delineate, "_delineate_in_megabasin"),
                                                 (trace_downstream, "_trace_downstream_in_megabasin")])
def test_an_unexpected_error_is_logged_with_its_traceback_at_debug_level(monkeypatch, caplog, function, inner):
    """
    Any other error is a warning too, with its type and message, and no advice about data files.

    Its traceback is logged at the DEBUG level, so that the bug can be found.
    A KeyboardInterrupt still stops the program.
    """
    def fail(error):
        def raiser(*args):
            raise error
        monkeypatch.setattr(delineator.core, inner, raiser)

    fail(IndexError("no such row"))
    with caplog.at_level(logging.DEBUG, logger="delineator.core"):
        result = function(64.71072, -21.60337)
    assert result in (None, (None, None, None))
    assert "IndexError: no such row" in caplog.text
    assert "damaged" not in caplog.text
    assert "Traceback (most recent call last)" in caplog.text

    fail(KeyboardInterrupt())
    with pytest.raises(KeyboardInterrupt):
        function(64.71072, -21.60337)


def test_filled_area_is_never_negative(tmp_path):
    """
    filled_area is 0, not -0.0, for a watershed whose polygon measures slightly smaller.

    filled_area is the polygon's measured area minus the sum of the unit
    catchment areas. For the Olfusa River at Selfoss the polygon measures a
    hair smaller than that sum, which used to round to -0.0. Filling can only
    add area, so filled_area must be zero or positive, and never negative zero.
    """
    config = DelineatorConfig(fill=True, rivers=False, outlets=False, output_dir=tmp_path)

    watershed_gdf, _, _ = delineate(63.93796, -21.00666, config)

    filled_area = watershed_gdf["filled_area"].iloc[0]
    assert filled_area >= 0
    assert math.copysign(1.0, filled_area) == 1.0


def test_delineate_closes_all_database_connections(tmp_path, monkeypatch):
    """
    Every sqlite connection that delineate() opens is closed by the time it returns.

    delineate() opens connections to the megabasins, basins and rivers databases.
    If any is left open, the .db file stays locked, which is a real problem on
    Windows. The test wraps sqlite3.connect to record each connection, then
    checks that running a query on each one raises ProgrammingError, which only
    happens on a closed connection.
    """
    opened = []
    real_connect = sqlite3.connect

    def tracking_connect(*args, **kwargs):
        conn = real_connect(*args, **kwargs)
        opened.append(conn)
        return conn

    monkeypatch.setattr(sqlite3, "connect", tracking_connect)

    config = DelineatorConfig(output_dir=tmp_path)
    watershed_gdf, _, _ = delineate(64.71072, -21.60337, config)

    assert watershed_gdf is not None
    assert opened  # the tracking wrapper actually saw connections
    for conn in opened:
        # executing on a closed connection raises ProgrammingError
        with pytest.raises(sqlite3.ProgrammingError):
            conn.execute("SELECT 1")


def test_cache_skips_repeat_upstream_queries(tmp_path, monkeypatch):
    """
    With cache=True, a second call for the same outlet reuses cached results and gives the same watershed.

    Counts calls to get_upstream_comids() and get_upstream_geometries(). The
    first delineation must query once; the second, for an outlet in the same
    home unit catchment, must not query again. Both watersheds must have equal
    geometry. The cache is cleared before and after so the test neither depends
    on nor affects other tests.
    """
    calls = {"comids": 0, "geoms": 0}
    real_comids = delineator.core.get_upstream_comids
    real_geoms = delineator.core.get_upstream_geometries

    def counting_comids(*args, **kwargs):
        calls["comids"] += 1
        return real_comids(*args, **kwargs)

    def counting_geoms(*args, **kwargs):
        calls["geoms"] += 1
        return real_geoms(*args, **kwargs)

    monkeypatch.setattr(delineator.core, "get_upstream_comids", counting_comids)
    monkeypatch.setattr(delineator.core, "get_upstream_geometries", counting_geoms)

    delineator.core.clear_cache()
    try:
        config = DelineatorConfig(
            cache=True,
            rivers=False,
            outlets=False,
            output_dir=tmp_path,
        )
        first_gdf, _, _ = delineate(64.71072, -21.60337, config)
        counts_after_first = dict(calls)
        second_gdf, _, _ = delineate(64.71072, -21.60337, config)
    finally:
        delineator.core.clear_cache()

    assert first_gdf is not None
    assert second_gdf is not None
    assert counts_after_first["comids"] == 1
    assert calls == counts_after_first
    assert first_gdf.geometry.iloc[0].equals(second_gdf.geometry.iloc[0])


def test_cache_stores_upstream_comids_as_compact_array(tmp_path):
    """
    The cache keeps upstream comids as an int64 array, not a list of Python ints.

    A large watershed has over 100,000 upstream comids. As a list, each one is a
    separate Python int object, and a full cache of them took more than twice
    the memory of the same IDs in an array. The cached array must hold the same
    comids that get_upstream_comids() returns.
    """
    delineator.core.clear_cache()
    try:
        config = DelineatorConfig(cache=True, rivers=False, outlets=False, output_dir=tmp_path)
        delineate(64.71072, -21.60337, config)
        (key, (cached_ids, _)), = [(k, v) for k, v in delineator.core._CACHE.items()
                                   if k[0] == "upstream"]
    finally:
        delineator.core.clear_cache()

    assert isinstance(cached_ids, array)
    assert cached_ids.typecode == "q"
    db_path = _find_data_file("basins27.db", DelineatorConfig())
    with closing(sqlite3.connect(db_path)) as conn:
        assert list(cached_ids) == get_upstream_comids(conn, key[1])


def test_cache_read_is_safe_from_an_eviction_on_another_thread(monkeypatch):
    """
    Another thread can't evict a key between _cache_get's lookup and its move_to_end().

    The web app delineates on several threads that share the cache. Before
    3.0.0, a _cache_put on one thread could evict the key that a _cache_get on
    another had just found, and move_to_end() then raised KeyError. Here
    move_to_end() waits until the other thread has tried to evict the key, or
    half a second: with the lock, that thread can't until the read is done.
    """
    trying_to_evict = threading.Event()
    evicted = threading.Event()

    class SlowCache(OrderedDict):
        def move_to_end(self, key, last=True):
            trying_to_evict.set()
            evicted.wait(timeout=0.5)
            super().move_to_end(key, last)

    monkeypatch.setattr(delineator.core, "_CACHE", SlowCache([(("union", 1), "oldest"), (("union", 2), "b")]))
    monkeypatch.setattr(delineator.core, "_CACHE_MAXSIZE", 2)

    def evict_oldest():
        trying_to_evict.wait(timeout=5)
        # Evicts the least recently used key: ("union", 1), unless the read has used it
        delineator.core._cache_put(("union", 3), "c")
        evicted.set()

    other_thread = threading.Thread(target=evict_oldest)
    other_thread.start()
    try:
        value = delineator.core._cache_get(("union", 1))
    finally:
        other_thread.join()

    assert value == "oldest"
    assert list(delineator.core._CACHE) == [("union", 1), ("union", 3)]


def test_downloader_accepts_bundled_iceland_data(tmp_path, capsys):
    """
    downloader(27) finds the bundled Iceland files and reports where they are.

    Iceland's data ships with the package, so even with an empty data_dir,
    downloader() must find all four files (basins, rivers, flow direction,
    accumulation) without downloading anything, and print each one's path.
    """
    downloader(27, data_dir=str(tmp_path))

    captured = capsys.readouterr()

    assert "Unit catchments file is at:" in captured.out
    assert "Rivers file is at:" in captured.out
    assert "Flow Direction file is at:" in captured.out
    assert "Flow Accumulation file is at:" in captured.out
    assert "basins27.db" in captured.out
    assert "rivers27.db" in captured.out
    assert "flowdir27.tif" in captured.out
    assert "accum27.tif" in captured.out


def _capture_downloader_paths(monkeypatch, **kwargs):
    """
    Run downloader() for megabasin 11 without network access and return the local paths it would use.

    Replaces _find_data_file with a stub that records the path for each file
    instead of checking for it or downloading it. Extra keyword arguments,
    such as data_dir, are passed through to downloader().
    """
    from delineator.download import _local_path
    paths = []
    monkeypatch.setattr(delineator.core, "_find_data_file",
                        lambda rel, config: paths.append(_local_path(rel, config)))
    downloader(11, **kwargs)
    return paths


def test_downloader_custom_data_dir_is_flat(monkeypatch, tmp_path):
    """
    With a custom data_dir, downloader() puts files directly in that folder.

    User-supplied data directories use a flat layout, with no version subfolder.
    This must match where delineate() looks when given the same data_dir,
    otherwise downloaded files would never be found.
    """
    paths = _capture_downloader_paths(monkeypatch, data_dir=str(tmp_path))

    assert paths
    assert all(p.parent == tmp_path for p in paths)


def test_downloader_default_data_dir_is_versioned(monkeypatch, tmp_path):
    """
    With the default data directory, downloader() puts files in a DATA_DIR_NAME subfolder.

    Default-managed data lives in a version-named subfolder (for example "v4"),
    so regenerated data files land in a fresh folder instead of mixing with old
    ones. The test clears DELINEATOR_DATA_DIR and points the default user data
    directory at tmp_path.
    """
    from delineator.constants import DATA_DIR_NAME
    monkeypatch.delenv("DELINEATOR_DATA_DIR", raising=False)
    monkeypatch.setattr("delineator.settings.user_data_dir", lambda *a, **k: str(tmp_path))

    paths = _capture_downloader_paths(monkeypatch)

    assert paths
    assert all(p.parent == tmp_path / DATA_DIR_NAME for p in paths)


def test_download_url_is_on_source_cooperative():
    """
    Data files download from the delineator product on Source Cooperative.

    The files are all in one folder there, with no folder per data version.
    """
    from delineator.download import _remote_url

    assert _remote_url("basins62.db") == "https://data.source.coop/mghydro/delineator/basins62.db"


def _http_error(status):
    """An HTTPError like the one pooch raises when a server answers with this status."""
    response = requests.Response()
    response.status_code = status
    return requests.HTTPError(f"{status} Error", response=response)


def _download_with_fake_hosts(monkeypatch, tmp_path, outcomes):
    """
    Run _download_file("basins11.db") against fake hosts, without network access.

    outcomes maps each fake host's base URL, in the order to try them, to what
    pooch.retrieve does there: raise the exception given, or succeed if None.
    Returns the result and the URLs tried, in order.
    """
    import delineator.download as download
    tried = []

    def fake_retrieve(url, known_hash, fname, path, progressbar):
        tried.append(url)
        outcome = outcomes[url.removesuffix("basins11.db")]
        if outcome is not None:
            raise outcome
        return str(Path(path) / fname)

    monkeypatch.setattr(download, "DATA_URLS", tuple(outcomes))
    monkeypatch.setattr(download, "_get_remote_file_size", lambda url: None)
    monkeypatch.setattr(download.pooch, "retrieve", fake_retrieve)
    config = DelineatorConfig(data_dir=tmp_path, auto_download=True)
    return download._download_file("basins11.db", config), tried


def test_download_fails_with_a_warning_when_the_data_dir_cant_be_made(tmp_path, caplog):
    """
    If the data directory can't be created, the download returns None with a warning.

    DelineatorConfig no longer creates the data directory, so the first
    download does. It must not raise: delineate() returns None on failure.
    A file stands in the way of the directory here, so no network is used.
    """
    import delineator.download as download
    blocker = tmp_path / "a_file"
    blocker.write_text("")
    config = DelineatorConfig(data_dir=blocker / "data", auto_download=True)

    with caplog.at_level(logging.WARNING):
        result = download._download_file("basins11.db", config)

    assert result is None
    assert "Could not create the data directory" in caplog.text


def test_download_tries_the_next_host_when_one_fails(monkeypatch, tmp_path, caplog):
    """
    If a host fails, _download_file tries the next one in DATA_URLS.

    The first fake host answers with a server error and the second serves the
    file, so the file must come from the second. A server error doesn't mean
    the data is out of date, so nothing says to upgrade.
    """
    with caplog.at_level(logging.WARNING):
        result, tried = _download_with_fake_hosts(monkeypatch, tmp_path, {
            "https://a.example/": _http_error(503),
            "https://b.example/": None,
        })

    assert tried == ["https://a.example/basins11.db", "https://b.example/basins11.db"]
    assert result == tmp_path / "basins11.db"
    assert "pip install --upgrade" not in caplog.text


@pytest.mark.parametrize("error", [
    _http_error(404),
    _http_error(410),
    ValueError("SHA256 hash of downloaded file (x) does not match the known hash: expected a but got b."),
], ids=["404", "410", "hash mismatch"])
def test_download_says_to_upgrade_when_the_server_has_other_data(monkeypatch, tmp_path, caplog, error):
    """
    When no host has this release's copy of a file, the warning says to upgrade delineator.

    The files on Source are all in one folder. When new data replaces them, an
    older release finds its files gone (404 or 410) or different (pooch's hash
    check fails). Upgrading is then the fix, and the warning must say so.
    """
    with caplog.at_level(logging.WARNING):
        result, _ = _download_with_fake_hosts(monkeypatch, tmp_path, {"https://a.example/": error})

    assert result is None
    assert "pip install --upgrade delineator" in caplog.text


def test_download_does_not_say_to_upgrade_after_a_network_error(monkeypatch, tmp_path, caplog):
    """
    A failed connection says nothing about the data's version, so the warning doesn't say to upgrade.
    """
    with caplog.at_level(logging.WARNING):
        result, _ = _download_with_fake_hosts(monkeypatch, tmp_path, {
            "https://a.example/": requests.ConnectionError("no route to host"),
        })

    assert result is None
    assert "Failed to download basins11.db" in caplog.text
    assert "pip install --upgrade" not in caplog.text


def test_download_reports_its_progress_while_it_runs(monkeypatch, tmp_path):
    """
    While pooch downloads a file, _downloads_in_progress lists it with the MB received, for the web app.

    The fake pooch.retrieve drives the progress bar as pooch does: it sets the
    size, adds whole chunks (so the last one goes past the size), then resets
    and fills the bar. The download is listed only while it runs.
    """
    import delineator.download as download
    mb = 1024 * 1024
    seen = []

    def fake_retrieve(url, known_hash, fname, path, progressbar):
        progressbar.total = 3 * mb
        progressbar.update(2 * mb)
        seen.append(download._downloads_in_progress())
        progressbar.update(2 * mb)
        seen.append(download._downloads_in_progress())
        progressbar.reset()
        progressbar.update(3 * mb)
        progressbar.close()
        return str(Path(path) / fname)

    monkeypatch.setattr(download, "_get_remote_file_size", lambda url: None)
    monkeypatch.setattr(download.pooch, "retrieve", fake_retrieve)
    config = DelineatorConfig(data_dir=tmp_path, auto_download=True)

    assert download._download_file("basins11.db", config) == tmp_path / "basins11.db"

    assert seen == [
        [{"file": "basins11.db", "done_mb": 2.0, "total_mb": 3.0}],
        [{"file": "basins11.db", "done_mb": 3.0, "total_mb": 3.0}],
    ]
    assert download._downloads_in_progress() == []


def test_download_progress_without_a_size_has_no_total():
    """A server that doesn't send the file's size gives total_mb None, and the MB received so far."""
    import delineator.download as download

    with download._DownloadProgress("rivers11.db") as progress:
        progress.total = 0
        progress.update(512 * 1024)
        assert download._downloads_in_progress() == [{"file": "rivers11.db", "done_mb": 0.5, "total_mb": None}]

    assert download._downloads_in_progress() == []


def test_failed_download_is_not_left_in_progress(monkeypatch, tmp_path):
    """A download that fails, as at an HTTP error before any data arrives, is no longer listed."""
    import delineator.download as download

    result, _ = _download_with_fake_hosts(monkeypatch, tmp_path, {"https://a.example/": _http_error(503)})

    assert result is None
    assert download._downloads_in_progress() == []


def test_stale_data_warning_lists_older_version_folders(monkeypatch, tmp_path, capsys):
    """
    The stale-data notice lists older version folders and legacy folders, not the current one.

    After a DATA_DIR_NAME bump, the previous version folder (for example "v3")
    still holds the old files. The notice should name it, along with the legacy
    "vector"/"raster" layout, and leave the current folder and unrelated
    folders out.
    """
    from types import SimpleNamespace
    from delineator import data
    from delineator.constants import DATA_DIR_NAME
    for name in (DATA_DIR_NAME, "v3", "v2.3", "vector", "notes"):
        (tmp_path / name).mkdir()
    monkeypatch.setattr(data, "_STALE_WARNED", False)

    data._warn_stale_data(SimpleNamespace(data_dir=tmp_path))

    listed = {line.strip() for line in capsys.readouterr().out.splitlines()}
    assert {str(tmp_path / n) for n in ("v3", "v2.3", "vector")} <= listed
    assert str(tmp_path / DATA_DIR_NAME) not in listed
    assert str(tmp_path / "notes") not in listed


def test_import_leaves_logging_unconfigured(tmp_path):
    """
    Importing delineator doesn't configure logging, so a program's own basicConfig still works.

    Before 3.0.0, the web app module called logging.basicConfig() when the
    package was imported, and a basicConfig after the import did nothing.
    Runs in a new interpreter, since this one has imported delineator already.
    """
    code = "import logging, delineator; print(len(logging.root.handlers))"

    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=tmp_path, check=True)

    assert result.stdout.strip() == "0"


@pytest.fixture
def pkg_logger(monkeypatch):
    """
    The "delineator" logger with no handlers and its level unset, all restored after the test.

    The test cuts it off from the root logger with _cut_off(), so that its
    own handlers are the only ones that count, and the test can choose
    whether the program has set up logging. That must happen in the test
    body, not here: as each test phase starts, pytest attaches its capture
    handlers to every logger that doesn't propagate, and they would count
    as the program's.
    """
    log = logging.getLogger("delineator")
    level = log.level
    monkeypatch.setattr(log, "propagate", log.propagate)  # restored after the test
    monkeypatch.setattr(log, "handlers", [])
    monkeypatch.setattr(delineator.core, "_verbose_handler", None)
    monkeypatch.setattr(delineator.core, "_level_before_verbose", None)
    log.setLevel(logging.NOTSET)
    yield log
    log.setLevel(level)


def _cut_off(log):
    """Stop *log* passing records to the root logger. Call it first thing in a test that uses pkg_logger."""
    log.propagate = False


def _set_verbose(verbose):
    delineator.core._enable_verbose_logging(DelineatorConfig(verbose=verbose))


def test_verbose_adds_a_console_handler_only_when_logging_is_not_set_up(pkg_logger):
    """
    verbose=True prints through the program's handlers if it has any, each message once.

    Before 3.0.0, it always added its own console handler, so with logging
    set up (as it always was after importing delineator), every message was
    printed twice.
    """
    _cut_off(pkg_logger)
    stream = io.StringIO()
    pkg_logger.addHandler(logging.StreamHandler(stream))

    _set_verbose(True)
    logging.getLogger("delineator.core").info("hello")

    assert len(pkg_logger.handlers) == 1
    assert stream.getvalue() == "hello\n"


def test_verbose_prints_when_logging_has_only_a_null_handler(pkg_logger):
    """
    A NullHandler prints nothing, so with only that set up, verbose=True still adds its console handler.

    Before, the NullHandler counted as the program's logging, and verbose=True
    printed nothing.
    """
    _cut_off(pkg_logger)
    pkg_logger.addHandler(logging.NullHandler())

    _set_verbose(True)

    assert delineator.core._verbose_handler is not None
    assert delineator.core._verbose_handler in pkg_logger.handlers


def test_verbose_false_undoes_verbose_true(pkg_logger):
    """
    verbose=True adds a console handler when nothing else prints, and verbose=False removes it.

    Before 3.0.0, verbose=False did nothing, so after one call with
    verbose=True, every later call in the process printed INFO messages.
    """
    _cut_off(pkg_logger)
    pkg_logger.setLevel(logging.WARNING)

    _set_verbose(True)
    assert pkg_logger.level == logging.INFO
    assert pkg_logger.handlers == [delineator.core._verbose_handler]

    _set_verbose(False)
    assert pkg_logger.level == logging.WARNING
    assert pkg_logger.handlers == []


def test_verbose_hands_over_to_logging_set_up_later(pkg_logger):
    """If the program sets up logging after a verbose call, the next one removes the extra console handler."""
    _cut_off(pkg_logger)
    _set_verbose(True)
    programs_handler = logging.StreamHandler(io.StringIO())
    pkg_logger.addHandler(programs_handler)

    _set_verbose(True)

    assert pkg_logger.handlers == [programs_handler]


def test_verbose_leaves_a_level_the_program_set(pkg_logger):
    """verbose never makes the logger quieter, and verbose=False leaves alone a level it didn't set."""
    _cut_off(pkg_logger)
    pkg_logger.setLevel(logging.DEBUG)

    _set_verbose(True)
    assert pkg_logger.level == logging.DEBUG
    _set_verbose(False)
    assert pkg_logger.level == logging.DEBUG
