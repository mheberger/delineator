"""
Tests for megabasin 58, Hawaii.

MERIT-Basins has no data for Hawaii. Its unit catchments and rivers were
derived from MERIT Hydro by data_mgmt/2_catchments/build_megabasin.py, so these
tests check that they behave like the others.

The lookup tests use only the bundled megabasins.db. The rest need Hawaii's
four data files (about 25 MB), so they are marked `network`.
"""
import sqlite3
from contextlib import closing

import pytest
from shapely.geometry import Point

from delineator import delineate, trace_downstream
from delineator.constants import HASHES, MEGABASINS_DB_FILE, VALID_MEGABASINS
from delineator.settings import DelineatorConfig
from delineator.spatial import _point_in_polygon_analysis

# (lat, lng) of a point on each of the main islands, and on Nihoa
ISLANDS = {
    "Hawaii": (19.60, -155.50),
    "Maui": (20.80, -156.25),
    "Kahoolawe": (20.55, -156.60),
    "Lanai": (20.83, -156.92),
    "Molokai": (21.13, -157.00),
    "Oahu": (21.47, -158.00),
    "Kauai": (22.05, -159.50),
    "Niihau": (21.90, -160.15),
    "Nihoa": (23.06, -161.92),
}

# USGS stream gages: (lat, lng), and the drainage area that USGS gives, in km².
# In narrow valleys, MERIT Hydro can send a stream's headwaters to its neighbor: on
# Maui, Hanawi Stream (16509000) gets 9 km² of Kopiliula Stream's. These are gages
# where it has the streams right.
WAIMEA_RIVER = (21.98078, -159.66025), 149.7   # 16031000, on a reach on Kauai
MANOA_STREAM = (21.29940, -157.81345), 12.9    # 16242000, on a tributary on Oahu
MAKALEHA_STREAM = (21.55934, -158.15320), 10.7  # 16211300, in a coastal catchment on Oahu


def _megabasin_at(lat, lng):
    """The megabasin that delineate() finds for a point, as in its step 2."""
    with closing(sqlite3.connect(MEGABASINS_DB_FILE)) as conn:
        return _point_in_polygon_analysis(conn, Point(lng, lat), table="megabasins", geom_col="geometry",
                                          id_col="basin", search_dist_km=5)


@pytest.mark.parametrize("island", ISLANDS)
def test_every_island_is_in_megabasin_58(island):
    """A point on each island is found in megabasin 58."""
    assert _megabasin_at(*ISLANDS[island]) == 58


def test_the_ocean_between_the_islands_is_in_no_megabasin():
    """A point in the channel between Oahu and Kauai, far from both, is in no megabasin."""
    assert _megabasin_at(21.75, -158.75) is None


def test_every_megabasin_has_hashes_for_its_four_files():
    """
    constants.HASHES has the four data files of each megabasin, and no others.

    A megabasin in VALID_MEGABASINS but not in HASHES is found by the lookup,
    and then fails with a KeyError when its files are downloaded.
    """
    expected = {name for nn in VALID_MEGABASINS
                for name in (f"accum{nn}.tif", f"flowdir{nn}.tif", f"basins{nn}.db", f"rivers{nn}.db")}
    assert set(HASHES) == expected


@pytest.mark.network
@pytest.mark.parametrize("high_res", [True, False])
def test_delineate_on_a_reach(high_res):
    """
    The Waimea River's watershed on Kauai has the area USGS gives, with its rivers.

    In low-res mode it includes the whole unit catchment of the outlet, so it is
    slightly larger.
    """
    outlet, area_km2 = WAIMEA_RIVER

    watershed, rivers, _ = delineate(*outlet, DelineatorConfig(high_res=high_res))

    assert watershed["area_km2"].iloc[0] == pytest.approx(area_km2, rel=0.02)
    assert watershed.geometry.iloc[0].geom_type == "Polygon"
    assert (rivers["comid"] // 1_000_000 == 58).all()


@pytest.mark.network
@pytest.mark.parametrize("gage", [MANOA_STREAM, MAKALEHA_STREAM], ids=["tributary", "coastal"])
def test_delineate_a_small_stream_with_a_lower_threshold(gage):
    """
    Streams that drain less than 25 km² are found with a lower stream_threshold_km2.

    Most of Hawaii's streams are like this. Makaleha Stream is in a
    coastal unit catchment. Neither has a river reach, so there are no rivers.
    """
    outlet, area_km2 = gage

    watershed, rivers, _ = delineate(*outlet, DelineatorConfig(stream_threshold_km2=2))

    assert watershed["area_km2"].iloc[0] == pytest.approx(area_km2, rel=0.05)
    assert rivers is None


@pytest.mark.network
def test_trace_downstream_to_the_sea():
    """The flow path from high on Kauai follows the Waimea River's reaches to the sea."""
    path = trace_downstream(22.10, -159.62, DelineatorConfig())

    assert path["type"].iloc[0] == "raster"
    assert (path["type"].iloc[1:] == "reach").all() and len(path) > 1
    lng, lat = path.geometry.iloc[-1].coords[-1]
    # The river's mouth, in the town of Waimea
    assert (lat, lng) == (pytest.approx(21.954, abs=0.01), pytest.approx(-159.664, abs=0.01))
