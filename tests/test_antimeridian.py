"""
Tests for megabasin 35, which continues past the 180° meridian into easternmost Russia.

Its data files store the longitudes there as 180 to 191. Up to data version v4,
its rasters end at 180°. Users give and get longitudes between -180 and 180, and
where there are no rasters, high-res mode falls back to low-res.

The real files are far too big for these tests. A stand-in is made from the
bundled Iceland data instead: the 83 unit catchments of one river, moved east
so that the 180° meridian runs through unit catchment 27000798, and renumbered
as megabasin 35. The right answers are then those for Iceland, moved the same
distance.
"""
import logging
import shutil
import sqlite3
from contextlib import closing
from types import SimpleNamespace

import geopandas as gpd
import numpy as np
import pytest
import rasterio
from rasterio.windows import Window
from shapely.affinity import translate
from shapely.geometry import Point

from delineator import building_blocks, core, delineate, trace_downstream
from delineator.data import _find_data_file
from delineator.queries import get_upstream_comids
from delineator.settings import DelineatorConfig
from delineator.spatial import _data_longitude

# The unit catchment at the river's mouth
MOUTH = 27000705

# The pixel edge in Iceland that is moved to the east edge of megabasin 35's
# rasters, half a pixel west of 180°, and how far that is: a whole number of pixels
EDGE = -21.0 - 0.5995833333333333
RASTER_EAST = 180 - 0.5 / 1200
MOVED = RASTER_EAST - EDGE

# (lat, lng) in Iceland. In the stand-in, EAST is east of 180° and the others
# are west of it.
EAST = (64.75, -21.45)
# On the river in 27000798, 200 m west of 180°. The river flows in from the east.
JUST_WEST = (64.71072, -21.60337)
# On a hillside in the same unit catchment. All that drains to it is west of 180°.
WEST_HILLSIDE = (64.70, -21.66)
# On the river in 27000780, all of which is west of 180°. Its watershed isn't.
WEST = (64.625, -21.70)


def _stand_in_point(point):
    """Where a point in Iceland is in the stand-in, as a user gives it: longitude between -180 and 180."""
    lat, lng = point
    lng += MOVED
    return lat, round(lng if lng < 180 else lng - 360, 6)


def _write_rasters(folder, east, blank=False):
    """Write flowdir35.tif and accum35.tif: Iceland's rasters around the basin, up to longitude *east*, moved."""
    folder.mkdir()
    for kind in ("flowdir", "accum"):
        with rasterio.open(_find_data_file(f"{kind}27.tif", DelineatorConfig())) as src:
            top, left = src.index(-21.9, 65.1)
            bottom, right = src.index(east + 0.5 / 1200, 64.35)
            window = Window(left, top, right - left, bottom - top)
            data = src.read(1, window=window)
            t = src.window_transform(window)
            transform = rasterio.Affine(t.a, t.b, t.c + MOVED, t.d, t.e, t.f)
            profile = dict(driver="GTiff", dtype=src.dtypes[0], count=1, crs=src.crs, nodata=src.nodata,
                           height=data.shape[0], width=data.shape[1], transform=transform)
        with rasterio.open(folder / f"{kind}35.tif", "w", **profile) as dst:
            dst.write(np.zeros_like(data) if blank else data, 1)


@pytest.fixture(scope="module")
def stand_in(tmp_path_factory):
    """
    Data directories for the stand-in, which differ in their rasters.

    ``cut`` has rasters that end at 180°, like those of data v4, ``wide`` has
    rasters that cover the whole basin, and in ``blank`` they are empty.
    """
    root = tmp_path_factory.mktemp("megabasin35")
    basins_db = _find_data_file("basins27.db", DelineatorConfig())
    with closing(sqlite3.connect(basins_db)) as conn:
        comids = get_upstream_comids(conn, MOUTH)
    where = f"comid IN ({', '.join(map(str, comids))})"

    def moved(gdf, id_columns):
        for column in id_columns:
            gdf[column] = gdf[column].where(gdf[column] == 0, gdf[column] + 8_000_000)
        gdf.geometry = gdf.geometry.translate(MOVED)
        return gdf

    catchments = moved(gpd.read_file(basins_db, layer="l0_basins", where=where), ["comid", "nextdown"])
    catchments.to_file(root / "basins35.db", layer="l0_basins", driver="SQLite")
    with closing(sqlite3.connect(root / "basins35.db")) as conn:
        conn.execute("CREATE TABLE catchment_hierarchy (l0_id INTEGER, l1_id INTEGER, l2_id INTEGER, "
                     "l3_id INTEGER, l4_id INTEGER)")
        conn.execute("CREATE TABLE expected_counts (parent_id INTEGER, level_name TEXT, expected_count INTEGER)")
        conn.executemany("INSERT INTO catchment_hierarchy (l0_id) VALUES (?)", [(int(c),) for c in catchments.comid])
        conn.commit()

    rivers = gpd.read_file(_find_data_file("rivers27.db", DelineatorConfig()), layer="rivers", where=where,
                           fid_as_index=True).rename_axis("comid").reset_index()
    moved(rivers, ["comid", "nextdownid"]).to_file(root / "rivers35.db", layer="rivers", driver="SQLite")

    _write_rasters(root / "cut", EDGE)
    _write_rasters(root / "wide", -19.7)
    _write_rasters(root / "blank", EDGE, blank=True)
    for name in ("cut", "wide", "blank"):
        for db in ("basins35.db", "rivers35.db"):
            shutil.copy(root / db, root / name)
    return SimpleNamespace(cut=root / "cut", wide=root / "wide", blank=root / "blank")


@pytest.fixture(autouse=True)
def in_megabasin_35(request, monkeypatch):
    """Look points near 180° up in the stand-in, which isn't where the real megabasin 35 is."""
    if "stand_in" in request.fixturenames:
        def find_megabasin(point, config):
            return 35 if abs(point.x) > 170 else 27

        monkeypatch.setattr(core, "_find_megabasin", find_megabasin)
        monkeypatch.setattr(building_blocks, "_find_megabasin", find_megabasin)


def _config(data_dir=None, **options):
    if data_dir is not None:
        options.update(data_dir=data_dir, auto_download=False)
    return DelineatorConfig(round_coordinates=False, **options)


def _assert_moved(result, iceland, by):
    """The geometries of *result* are those of *iceland*, moved *by* degrees of longitude."""
    assert len(result) == len(iceland)
    for ours, theirs in zip(result.geometry, iceland.geometry, strict=True):
        theirs = translate(theirs, by)
        if ours.area > 0:
            assert ours.symmetric_difference(theirs).area < 1e-6 * theirs.area
        else:
            assert ours.equals_exact(theirs, 1e-6)


# ── Finding the megabasin ─────────────────────────

@pytest.mark.parametrize(("lat", "lng", "megabasin"), [
    (66.2, -173.5, 35),     # Chukotka, east of 180°
    (66.05, -170.3, 35),
    (71.2, -179.3, 35),     # Wrangel Island, on both sides
    (71.2, 179.6, 35),
    (67.5, 160.0, 35),
    (63.4, -170.4, 81),     # St. Lawrence Island, Alaska, at the same longitudes
    (64.71072, -21.60337, 27),
    (62.0, -175.0, None),   # the Bering Sea
])
def test_find_megabasin_on_both_sides_of_180(lat, lng, megabasin):
    """
    A point in easternmost Russia is found in megabasin 35, though the outline has longitudes up to 191 there.

    Up to delineator 3.0.0, a point there wasn't in any megabasin.
    """
    assert core._find_megabasin(Point(lng, lat), DelineatorConfig()) == megabasin


def test_data_longitude_moves_only_points_past_180_in_megabasin_35():
    """Only a western longitude in a megabasin that continues past 180° is stored differently in the data."""
    assert _data_longitude(-175.5, 35) == 184.5
    assert _data_longitude(175.5, 35) == 175.5
    assert _data_longitude(-175.5, 81) == -175.5


# ── delineate() ───────────────────────────────────

@pytest.mark.parametrize("high_res", [True, False])
def test_delineate_east_of_180_without_rasters(stand_in, caplog, high_res):
    """
    A point east of 180° gets the low-res watershed, in the usual longitudes, though the rasters end at 180°.

    In high-res mode, a warning says so, and there is no snapped outlet.
    """
    lat, lng = _stand_in_point(EAST)
    assert -180 < lng < -179

    with caplog.at_level(logging.WARNING, logger="delineator"):
        watershed, rivers, outlets = delineate(lat, lng, _config(stand_in.cut, high_res=high_res))

    expected = delineate(*EAST, _config(high_res=False))
    _assert_moved(watershed, expected[0], MOVED - 360)
    _assert_moved(rivers.sort_values("comid"), expected[1].sort_values("comid"), MOVED - 360)
    assert watershed["area_km2"].iloc[0] == pytest.approx(expected[0]["area_km2"].iloc[0], abs=0.11)
    assert outlets["type"].tolist() == ["requested"]
    assert outlets.geometry.iloc[0].coords[0] == (lng, lat)
    assert "outlet_lng" not in watershed
    assert watershed.crs == "EPSG:4326"
    assert ("low-res mode instead" in caplog.text) == high_res


def test_delineate_east_of_180_with_rasters(stand_in, caplog):
    """If the rasters are ever extended past 180°, high-res mode works there with no change to the code."""
    lat, lng = _stand_in_point(EAST)

    with caplog.at_level(logging.WARNING, logger="delineator"):
        watershed, _, outlets = delineate(lat, lng, _config(stand_in.wide))

    expected = delineate(*EAST, _config())
    _assert_moved(watershed, expected[0], MOVED - 360)
    assert outlets["type"].tolist() == ["requested", "snapped"]
    assert watershed["outlet_lng"].iloc[0] == pytest.approx(outlets.geometry.iloc[1].x, abs=1e-4)
    assert -180 < watershed["outlet_lng"].iloc[0] < -179
    assert "low-res" not in caplog.text


@pytest.mark.parametrize("data", ["cut", "wide"])
def test_delineate_west_of_180_keeps_a_watershed_that_crosses_it_in_one_piece(stand_in, caplog, data):
    """
    From a point west of 180°, the watershed runs on past 180 rather than being split in two.

    The outlet's own unit catchment is covered by the rasters, so it is high-res.
    """
    with caplog.at_level(logging.WARNING, logger="delineator"):
        watershed, _, outlets = delineate(*_stand_in_point(WEST), _config(getattr(stand_in, data)))

    _assert_moved(watershed, delineate(*WEST, _config())[0], MOVED)
    assert watershed.total_bounds[0] < 180 < watershed.total_bounds[2]
    assert outlets["type"].tolist() == ["requested", "snapped"]
    assert "low-res" not in caplog.text


def test_delineate_is_low_res_if_the_flow_comes_from_past_the_rasters(stand_in, caplog):
    """
    If the river flows to the outlet from beyond the rasters, the watershed is low-res, not cut off at 180°.

    Up to delineator 3.0.0, the part of the unit catchment past 180° was left out, with no warning.
    """
    with caplog.at_level(logging.WARNING, logger="delineator"):
        watershed, _, _ = delineate(*_stand_in_point(JUST_WEST), _config(stand_in.cut))

    _assert_moved(watershed, delineate(*JUST_WEST, _config(high_res=False))[0], MOVED)
    assert "end inside the outlet's unit catchment" in caplog.text


def test_delineate_stays_high_res_if_all_the_flow_is_on_the_rasters(stand_in, caplog):
    """In the same unit catchment, an outlet that nothing past 180° drains to still gets a high-res watershed."""
    config = {"snapping": False, "clean": False}

    with caplog.at_level(logging.WARNING, logger="delineator"):
        watershed, _, _ = delineate(*_stand_in_point(WEST_HILLSIDE), _config(stand_in.cut, **config))

    _assert_moved(watershed, delineate(*WEST_HILLSIDE, _config(**config))[0], MOVED)
    assert "low-res" not in caplog.text


def test_blank_rasters_fall_back_to_low_res(stand_in, caplog):
    """
    Where the rasters are blank, as over Wrangel Island in data v4, the results are low-res too.

    Up to delineator 3.0.0, delineate() returned None there, and
    trace_downstream() a flow path that ended at once.
    """
    with caplog.at_level(logging.WARNING, logger="delineator"):
        watershed, _, _ = delineate(*_stand_in_point(WEST), _config(stand_in.blank))
        path = trace_downstream(*_stand_in_point(WEST), _config(stand_in.blank))

    _assert_moved(watershed, delineate(*WEST, _config(high_res=False))[0], MOVED)
    _assert_moved(path, trace_downstream(*WEST, _config(high_res=False)), MOVED)
    assert caplog.text.count("are blank") == 2


# ── trace_downstream() ────────────────────────────

@pytest.mark.parametrize("data", ["cut", "wide"])
def test_trace_downstream_from_east_of_180(stand_in, caplog, data):
    """A flow path from east of 180° crosses it in one line, and without rasters it starts on the river."""
    lat, lng = _stand_in_point(EAST)

    with caplog.at_level(logging.WARNING, logger="delineator"):
        path = trace_downstream(lat, lng, _config(getattr(stand_in, data)))

    expected = trace_downstream(*EAST, _config(high_res=data == "wide"))
    _assert_moved(path, expected, MOVED - 360)
    assert path["type"].tolist() == expected["type"].tolist()
    assert path["dist_km"].tolist() == pytest.approx(expected["dist_km"].tolist(), abs=0.02)
    assert path.total_bounds[0] < -180 < path.total_bounds[2]
    assert ("low-res mode instead" in caplog.text) == (data == "cut")


def test_trace_downstream_does_not_end_where_the_rasters_do(stand_in, tmp_path, caplog):
    """
    A path that flows off the rasters on land follows the river from there, in low-res mode.

    Up to delineator 3.0.0, it ended at 180°, as if at a river mouth. Here
    the walk is sent east across the edge.
    """
    lat, lng = 64.71, RASTER_EAST - 0.3 / 1200
    data_dir = shutil.copytree(stand_in.blank, tmp_path / "data")
    for name, value in (("flowdir35.tif", 1), ("accum35.tif", 5)):  # 1 is east
        with rasterio.open(data_dir / name, "r+") as dst:
            data = dst.read(1)
            data[dst.index(lng, lat)] = value
            dst.write(data, 1)

    with caplog.at_level(logging.WARNING, logger="delineator"):
        path = trace_downstream(lat, lng, _config(data_dir))

    assert "leaves the rasters" in caplog.text
    assert path["comid"].tolist() == [35000798, 35000780, 35000744, 35000705]


# ── building_blocks ───────────────────────────────

def test_building_blocks_take_usual_longitudes_and_return_those_of_the_data(stand_in, caplog):
    """
    find_unit_catchment() finds a point east of 180°, and geometries keep the data's longitudes.

    That way the pieces of a watershed on both sides of 180° fit together.
    Without rasters, split_catchment() returns None with a warning.
    """
    lat, lng = _stand_in_point(EAST)

    comid = building_blocks.find_unit_catchment(lat, lng, _config(stand_in.cut))
    assert comid == building_blocks.find_unit_catchment(*EAST) + 8_000_000

    polygon = building_blocks.unit_catchments([comid], _config(stand_in.cut)).geometry.iloc[0]
    assert polygon.contains(Point(lng + 360, lat))

    split = building_blocks.split_catchment(comid, lat, lng, _config(stand_in.wide))
    assert polygon.buffer(1e-6).contains(split.polygon)
    assert split.lng > 180

    with caplog.at_level(logging.WARNING, logger="delineator"):
        assert building_blocks.split_catchment(comid, lat, lng, _config(stand_in.cut)) is None
    assert "can't be split there" in caplog.text
