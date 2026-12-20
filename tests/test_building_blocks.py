"""
Tests for delineator.building_blocks, on the bundled Iceland data.

The building blocks are the steps of delineate() as public functions, for
programs such as upstream-delineator that need the pieces. The key test is
that the pieces fit back together: the split home catchment plus the unit
catchments upstream of it make the watershed delineate() returns.
"""

import pytest
from pyproj import Geod
from shapely.geometry import MultiPolygon, Point, Polygon, box
from shapely.ops import unary_union

from delineator import delineate
from delineator.building_blocks import (SplitCatchment, close_holes, find_unit_catchment,
                                        polygon_area_km2, river_reaches, split_catchment,
                                        unit_catchments, upstream_catchments)
from delineator.settings import DelineatorConfig

# The outlet used in test_core, on the Nordurá with 10 unit catchments upstream
OUTLET = (64.71072, -21.60337)
OUTLET_COMID = 27000798

# A point on a small tributary inside unit catchment 27000373, whose two
# upstream neighbours join the mainstem, not the tributary (see test_core)
TRIBUTARY_OUTLET = (65.75417, -22.29167)
TRIBUTARY_COMID = 27000373

# A point in coastal unit catchment 27900014, in the north-west (see test_coastal)
COASTAL_POINT = (65.63167, -23.70958)
COASTAL_COMID = 27900014

# The North Atlantic, outside every megabasin
OCEAN_POINT = (60.0, -30.0)

# Paris, in megabasin 23, whose data is not bundled
PARIS = (48.85, 2.35)

_GEOD = Geod(ellps="WGS84")


@pytest.fixture
def no_data_config(tmp_path):
    """A config with an empty data directory and downloads off."""
    return DelineatorConfig(data_dir=tmp_path, auto_download=False)


# find_unit_catchment

def test_find_unit_catchment_returns_comid():
    comid = find_unit_catchment(*OUTLET)
    assert comid == OUTLET_COMID
    assert type(comid) is int


def test_find_unit_catchment_coastal():
    assert find_unit_catchment(*COASTAL_POINT) == COASTAL_COMID


def test_find_unit_catchment_ocean_returns_none():
    assert find_unit_catchment(*OCEAN_POINT) is None


@pytest.mark.parametrize("lat, lng", [(95.0, -21.6), (64.7, 200.0), (float("nan"), -21.6)])
def test_find_unit_catchment_invalid_coordinates(lat, lng):
    with pytest.raises(ValueError):
        find_unit_catchment(lat, lng)


def test_find_unit_catchment_missing_data(no_data_config):
    with pytest.raises(FileNotFoundError, match="basins23.db"):
        find_unit_catchment(*PARIS, no_data_config)


# upstream_catchments

def test_upstream_catchments_drain_to_comid():
    """The list starts with the COMID, and every other unit catchment drains to it."""
    comids = upstream_catchments(OUTLET_COMID)
    assert comids[0] == OUTLET_COMID
    assert len(comids) == 11
    assert len(set(comids)) == len(comids)

    nextdown = dict(zip(unit_catchments(comids)["comid"], unit_catchments(comids)["nextdown"],
                        strict=True))
    for comid in comids[1:]:
        steps = 0
        while comid != OUTLET_COMID:
            comid = nextdown[comid]
            steps += 1
            assert steps < len(comids)


def test_upstream_catchments_coastal_is_alone():
    assert upstream_catchments(COASTAL_COMID) == [COASTAL_COMID]


def test_upstream_catchments_unknown_comid():
    with pytest.raises(ValueError, match="27999999"):
        upstream_catchments(27999999)


@pytest.mark.parametrize("comid, error", [
    (123, ValueError),          # too short
    (10000001, ValueError),     # megabasin 10 doesn't exist
    (91000001, ValueError),     # Greenland, left out of the data
    (True, ValueError),
    ("27000798", TypeError),
    (27000798.0, TypeError),
    (None, TypeError),
])
def test_upstream_catchments_invalid_comid(comid, error):
    with pytest.raises(error):
        upstream_catchments(comid)


def test_upstream_catchments_missing_data(no_data_config):
    with pytest.raises(FileNotFoundError, match="basins23.db"):
        upstream_catchments(23000001, no_data_config)


# unit_catchments

def test_unit_catchments_columns_and_order():
    comids = list(reversed(upstream_catchments(OUTLET_COMID)))
    gdf = unit_catchments(comids + comids[:3])  # repeats are ignored

    assert list(gdf["comid"]) == comids
    assert list(gdf.columns) == ["comid", "area_km2", "nextdown", "geometry"]
    assert gdf.crs.to_epsg() == 4326
    assert str(gdf["comid"].dtype) == "int64"
    assert str(gdf["nextdown"].dtype) == "int64"
    assert set(gdf.geometry.geom_type) <= {"Polygon", "MultiPolygon"}
    assert (gdf["area_km2"] > 0).all()


def test_unit_catchments_area_matches_geometry():
    """area_km2 is the area of the polygon, within the rounding of the data."""
    gdf = unit_catchments(upstream_catchments(OUTLET_COMID))
    for area, geom in zip(gdf["area_km2"], gdf.geometry, strict=True):
        assert polygon_area_km2(geom) == pytest.approx(area, rel=0.01)


def test_unit_catchments_outlet_drains_out():
    """The unit catchment at the outlet drains into one outside the watershed."""
    comids = upstream_catchments(OUTLET_COMID)
    gdf = unit_catchments(comids).set_index("comid")
    assert gdf.loc[OUTLET_COMID, "nextdown"] not in comids
    assert set(gdf.loc[comids[1:], "nextdown"]) <= set(comids)


def test_unit_catchments_empty():
    gdf = unit_catchments([])
    assert gdf.empty
    assert list(gdf.columns) == ["comid", "area_km2", "nextdown", "geometry"]
    assert gdf.crs.to_epsg() == 4326


def test_unit_catchments_unknown_comid():
    with pytest.raises(ValueError, match="27999999"):
        unit_catchments([OUTLET_COMID, 27999999])


def test_unit_catchments_missing_data(no_data_config):
    with pytest.raises(FileNotFoundError, match="basins23.db"):
        unit_catchments([23000001], no_data_config)


def test_unit_catchments_reads_in_batches(monkeypatch):
    """A list longer than one batch is read in several queries, with nothing lost."""
    from delineator import building_blocks
    monkeypatch.setattr(building_blocks, "_BATCH_SIZE", 3)
    comids = upstream_catchments(OUTLET_COMID)
    assert list(unit_catchments(comids)["comid"]) == comids
    assert list(river_reaches(comids)["comid"]) == comids


# river_reaches

def test_river_reaches_columns_and_order():
    comids = upstream_catchments(OUTLET_COMID)
    gdf = river_reaches(comids)

    assert list(gdf["comid"]) == comids
    assert list(gdf.columns) == ["comid", "lengthkm", "uparea", "sorder", "nextdownid", "geometry"]
    assert gdf.crs.to_epsg() == 4326
    assert set(gdf.geometry.geom_type) == {"LineString"}
    assert (gdf["lengthkm"] > 0).all()


def test_river_reaches_leave_out_coastal():
    """A coastal unit catchment has no reach, so no row."""
    gdf = river_reaches([COASTAL_COMID, OUTLET_COMID])
    assert list(gdf["comid"]) == [OUTLET_COMID]
    assert river_reaches([COASTAL_COMID]).empty


def test_river_reaches_start_at_downstream_end():
    """Each line starts at its downstream end, where the reach below it begins."""
    gdf = river_reaches(upstream_catchments(OUTLET_COMID)).set_index("comid")
    joined = gdf[gdf["nextdownid"].isin(gdf.index)]
    assert not joined.empty
    for comid, row in joined.iterrows():
        downstream_end = Point(row.geometry.coords[0])
        below_upstream_end = Point(gdf.loc[row["nextdownid"]].geometry.coords[-1])
        assert downstream_end.distance(below_upstream_end) < 0.002, comid


def test_river_reaches_missing_data(no_data_config):
    with pytest.raises(FileNotFoundError, match="rivers23.db"):
        river_reaches([23000001], no_data_config)


# split_catchment

def test_split_catchment_on_mainstem():
    split = split_catchment(OUTLET_COMID, *OUTLET)

    assert isinstance(split, SplitCatchment)
    assert split.on_mainstem is True
    assert isinstance(split.polygon, Polygon | MultiPolygon)
    assert split.polygon.is_valid
    home = unit_catchments([OUTLET_COMID]).iloc[0]
    assert 0 < polygon_area_km2(split.polygon) < home["area_km2"]
    # The snapped outlet is near the point given, inside the home catchment
    assert abs(split.lat - OUTLET[0]) < 0.01 and abs(split.lng - OUTLET[1]) < 0.01
    assert home.geometry.buffer(0.001).contains(Point(split.lng, split.lat))


# The middle vertex of the reach of unit catchment 27000004, a headwater
# catchment: no other unit catchment drains into it
HEADWATER_COMID = 27000004
HEADWATER_OUTLET = (65.9675, -22.660833)


def test_split_catchment_on_a_headwater_reach():
    """
    In a headwater unit catchment, an outlet on the reach is on the mainstem too.

    Nothing flows in from upstream, so the outlet's drainage area decides it,
    against the 25 km² where MERIT-Basins starts a reach.
    """
    split = split_catchment(HEADWATER_COMID, *HEADWATER_OUTLET)

    assert split is not None
    assert (split.lat, split.lng) == pytest.approx(HEADWATER_OUTLET, abs=1e-6)
    assert split.on_mainstem is True


def test_split_catchment_off_mainstem():
    """A point on a tributary in its unit catchment is off the reach."""
    config = DelineatorConfig(stream_threshold_km2=1.0)
    split = split_catchment(TRIBUTARY_COMID, *TRIBUTARY_OUTLET, config)
    assert split is not None
    assert split.on_mainstem is False
    assert polygon_area_km2(split.polygon) == pytest.approx(21.6, abs=2)


def test_split_catchment_coastal():
    split = split_catchment(COASTAL_COMID, *COASTAL_POINT)
    assert split is not None
    assert polygon_area_km2(split.polygon) > 0


def test_split_catchment_cannot_snap_returns_none(caplog):
    """With a threshold above the catchment's largest stream, there is nothing to snap to."""
    config = DelineatorConfig(stream_threshold_km2=50_000)
    assert split_catchment(OUTLET_COMID, *OUTLET, config) is None
    assert "stream_threshold_km2" in caplog.text


def test_split_catchment_unknown_comid():
    with pytest.raises(ValueError, match="27999999"):
        split_catchment(27999999, *OUTLET)


def test_split_catchment_missing_data(no_data_config):
    with pytest.raises(FileNotFoundError):
        split_catchment(23000001, *PARIS, no_data_config)


def test_building_blocks_make_the_delineated_watershed(tmp_path):
    """
    The split home catchment plus the unit catchments upstream make the watershed delineate() returns.

    This is what upstream-delineator relies on: subbasins built from the
    pieces cover the same watershed. Filling and cleaning are off, so that
    delineate() returns the union as it is.
    """
    config = DelineatorConfig(fill=False, clean=False, rivers=False, outlets=False,
                              output_dir=tmp_path)
    watershed_gdf, _, _ = delineate(*OUTLET, config)
    watershed = watershed_gdf.geometry.iloc[0]

    comid = find_unit_catchment(*OUTLET, config)
    comids = upstream_catchments(comid, config)
    split = split_catchment(comid, *OUTLET, config)
    pieces = unary_union([split.polygon, *unit_catchments(comids[1:], config).geometry])

    assert polygon_area_km2(pieces) == pytest.approx(polygon_area_km2(watershed), rel=0.001)
    assert polygon_area_km2(pieces.symmetric_difference(watershed)) < 0.01 * polygon_area_km2(watershed)
    assert watershed_gdf["outlet_lat"].iloc[0] == round(split.lat, 4)
    assert watershed_gdf["outlet_lng"].iloc[0] == round(split.lng, 4)


# polygon_area_km2

def test_polygon_area_km2_matches_geodesic_area():
    for geom in (box(-22, 64, -21, 65), box(10, -1, 11, 0),
                 MultiPolygon([box(-22, 64, -21.5, 64.5), box(-21, 64, -20.5, 64.5)])):
        geodesic = abs(_GEOD.geometry_area_perimeter(geom)[0]) / 1e6
        assert polygon_area_km2(geom) == pytest.approx(geodesic, rel=0.001)


def test_polygon_area_km2_empty_is_zero():
    assert polygon_area_km2(Polygon()) == 0.0


def test_polygon_area_km2_rejects_other_geometries():
    with pytest.raises(TypeError):
        polygon_area_km2(Point(0, 0))


# close_holes

def _with_holes() -> Polygon:
    """A 1° box at 64° N with a hole of about 0.5 km² and one of about 120 km²."""
    small = box(-21.505, 64.495, -21.495, 64.5)
    large = box(-21.3, 64.2, -21.1, 64.3)
    return Polygon(box(-22, 64, -21, 65).exterior.coords,
                   holes=[small.exterior.coords, large.exterior.coords])


def test_close_holes_fills_small_keeps_large():
    filled = close_holes(_with_holes(), 1.0)
    assert len(filled.interiors) == 1
    assert Polygon(filled.interiors[0]).area > 0.01


def test_close_holes_zero_fills_all():
    assert len(close_holes(_with_holes(), 0).interiors) == 0


def test_close_holes_multipolygon():
    multi = MultiPolygon([_with_holes(), box(-20, 64, -19, 65)])
    filled = close_holes(multi, 0)
    assert isinstance(filled, MultiPolygon)
    assert all(len(p.interiors) == 0 for p in filled.geoms)


def test_close_holes_rejects_negative_area():
    with pytest.raises(ValueError):
        close_holes(_with_holes(), -1)
