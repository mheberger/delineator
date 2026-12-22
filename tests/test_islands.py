"""
Tests for the megabasins of small islands: 19 (Indian Ocean), 39 (Arctic),
59 (Pacific) and 69 (Atlantic).

Like Hawaii (test_hawaii.py), they aren't in MERIT-Basins, and were derived from
MERIT Hydro by data_mgmt/2_catchments/build_megabasin.py. Megabasin 59
continues past the 180° meridian, and borders on megabasin 55 in Fiji.

The lookup tests use only the bundled megabasins.db. The rest need the islands'
data files (about 90 MB), so they are marked `network`.
"""
import pytest
from shapely.geometry import Point

from delineator import delineate, trace_downstream
from delineator.core import _find_megabasin
from delineator.settings import DelineatorConfig

# megabasin: {island: (lat, lng) of a point on it}
ISLANDS = {
    19: {
        "Reunion": (-21.10, 55.50), "Mauritius": (-20.30, 57.55), "Rodrigues": (-19.71, 63.43),
        "Mahe, Seychelles": (-4.68, 55.47), "Kerguelen": (-49.30, 69.50), "Crozet Islands": (-46.42, 51.75),
        "Marion Island": (-46.90, 37.75), "Heard Island": (-53.10, 73.50), "Amsterdam Island": (-37.83, 77.55),
        "Christmas Island": (-10.48, 105.63),
    },
    39: {"Wiese Island": (79.50, 76.98), "Henrietta Island": (77.10, 156.50)},
    59: {
        "Savaii, Samoa": (-13.60, -172.50), "Tutuila, American Samoa": (-14.30, -170.73),
        "Tongatapu, Tonga": (-21.15, -175.30), "Rarotonga, Cook Islands": (-21.23, -159.78),
        "Tahiti": (-17.65, -149.45), "Nuku Hiva": (-8.87, -140.10), "Kiritimati": (1.85, -157.35),
        "Pitcairn": (-25.07, -130.10), "Easter Island": (-27.12, -109.35), "Chatham Island": (-43.90, -176.50),
        "Wallis": (-13.28, -176.20), "Raoul Island": (-29.26, -177.92), "Lakeba, Fiji": (-18.20, -178.80),
    },
    69: {
        "Sao Miguel, Azores": (37.78, -25.50), "Flores, Azores": (39.45, -31.20),
        "Santiago, Cape Verde": (15.10, -23.65), "Fogo, Cape Verde": (14.93, -24.35), "Bermuda": (32.30, -64.78),
        "Ascension": (-7.95, -14.36), "Saint Helena": (-15.97, -5.71), "Tristan da Cunha": (-37.11, -12.28),
        "South Georgia": (-54.40, -36.70), "Bouvet Island": (-54.42, 3.36), "Trindade": (-20.51, -29.32),
    },
}

# Rivers with a published drainage area: megabasin, outlet (lat, lng), and that area in km²
RIVERS = {
    "Papenoo, Tahiti": (59, (-17.5117, -149.4200), 91),
    "Grand River South East, Mauritius": (19, (-20.2892, 57.7817), 161.9),
    "Ribeira Seca, Santiago": (69, (15.1283, -23.5208), 71.5),
}

# On Taveuni, in Fiji: the mouth of a stream west of 180° whose basin lies on both
# sides, and a point in the basin east of 180°
TAVEUNI_MOUTH = (-16.8400, 179.9692)
TAVEUNI_EAST = (-16.8600, -179.9900)


@pytest.mark.parametrize(("megabasin", "island"), [(nn, name) for nn, names in ISLANDS.items() for name in names])
def test_every_island_is_in_its_megabasin(megabasin, island):
    """A point on each island is found in the megabasin of its ocean."""
    lat, lng = ISLANDS[megabasin][island]
    assert _find_megabasin(Point(lng, lat), DelineatorConfig()) == megabasin


@pytest.mark.parametrize(("lat", "lng", "megabasin"), [
    (*TAVEUNI_MOUTH, 59),
    (*TAVEUNI_EAST, 59),
    (-16.95, 179.93, 55),   # Taveuni, in basins that end west of 180°
    (-16.55, 179.40, 55),   # Vanua Levu
    (-17.80, 178.00, 55),   # Viti Levu
])
def test_fiji_is_divided_along_drainage_basins(lat, lng, megabasin):
    """
    Megabasin 55 ends at 180°. The basins that cross it are in 59, the part west of 180° too.

    So no watershed is cut at the meridian.
    """
    assert _find_megabasin(Point(lng, lat), DelineatorConfig(search_dist=0.1)) == megabasin


def test_the_open_ocean_is_in_no_megabasin():
    """A point between Tahiti and Easter Island is in no megabasin."""
    assert _find_megabasin(Point(-120.0, -20.0), DelineatorConfig()) is None


@pytest.mark.network
@pytest.mark.parametrize("river", RIVERS)
def test_delineate_a_river_with_a_known_area(river):
    """The watershed has the published area, to within 5%, and its rivers are in the right megabasin."""
    megabasin, outlet, area_km2 = RIVERS[river]

    watershed, rivers, _ = delineate(*outlet, DelineatorConfig())

    assert watershed["area_km2"].iloc[0] == pytest.approx(area_km2, rel=0.05)
    assert (rivers["comid"] // 1_000_000 == megabasin).all()
    assert watershed.geometry.iloc[0].distance(Point(outlet[1], outlet[0])) < 0.001


@pytest.mark.network
def test_delineate_in_the_smallest_megabasin():
    """Megabasin 39 has two river reaches, too few for any aggregation level."""
    watershed, _, _ = delineate(79.50, 76.98, DelineatorConfig())
    assert watershed["area_km2"].iloc[0] > 1


@pytest.mark.network
@pytest.mark.parametrize(("outlet", "west", "east"), [
    (TAVEUNI_MOUTH, 179.969, 180.019),
    (TAVEUNI_EAST, -180.031, -179.981),
], ids=["from the west", "from the east"])
def test_a_watershed_in_fiji_that_crosses_180(outlet, west, east):
    """From either side of 180°, the watershed is whole, and on the side of the outlet."""
    watershed, _, _ = delineate(*outlet, DelineatorConfig())

    assert watershed["area_km2"].iloc[0] == pytest.approx(7.6, abs=0.1)
    minx, _, maxx, _ = watershed.total_bounds
    assert (minx, maxx) == (pytest.approx(west, abs=0.002), pytest.approx(east, abs=0.002))


@pytest.mark.network
def test_the_closed_crater_on_tofua():
    """
    Tofua's crater, in Tonga, drains 24.9 km² to a lake: a sink catchment with no reach.

    A watershed there is the whole crater, and a flow path ends in the lake.
    """
    watershed, rivers, _ = delineate(-19.76, -175.075, DelineatorConfig())
    path = trace_downstream(-19.755, -175.07, DelineatorConfig())

    assert watershed["area_km2"].iloc[0] == pytest.approx(24.9, abs=0.1)
    assert rivers is None
    assert list(path["type"]) == ["raster"]
    lng, lat = path.geometry.iloc[0].coords[-1]
    assert watershed.geometry.iloc[0].contains(Point(lng, lat))


@pytest.mark.network
def test_trace_downstream_on_tahiti():
    """The flow path down the Papenoo valley ends at the river's mouth, with longitudes in the usual range."""
    path = trace_downstream(-17.62, -149.42, DelineatorConfig())

    assert list(path["type"]) == ["raster", "reach"]
    lng, lat = path.geometry.iloc[-1].coords[-1]
    assert (lat, lng) == (pytest.approx(-17.5117, abs=0.001), pytest.approx(-149.42, abs=0.001))
