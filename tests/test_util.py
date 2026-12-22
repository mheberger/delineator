"""
Test suite for the util module and the DelineatorConfig dataclass.
Written by the PyCharm AI Assistant.
"""

import dataclasses
import math
from pathlib import Path
import geopandas as gpd
import pytest
from pyproj import Geod
from shapely.geometry import LineString, MultiLineString, MultiPolygon, Point, Polygon, box

from delineator.constants import KM_PER_DEGREE
from delineator.settings import DelineatorConfig
from delineator.util import (
    _close_holes,
    _ring_area_km2,
    _validate_outlet_coordinates,
    earth_radius,
    pixel_area,
    write_outputs,
)


def test_delineator_config_creates_no_directories(monkeypatch, tmp_path):
    """
    Making a DelineatorConfig creates neither the output nor the data directory.

    Before 3.0.0, DelineatorConfig() made an output folder in the working
    directory, so delineate() and every click in the web app left one behind,
    and they failed where it couldn't be made. It also made the data
    directory, given or from DELINEATOR_DATA_DIR. write_outputs and the first
    download now create them.
    """
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("DELINEATOR_OUTPUT_DIR", raising=False)
    monkeypatch.setenv("DELINEATOR_DATA_DIR", str(tmp_path / "env_data"))

    default = DelineatorConfig()
    given = DelineatorConfig(data_dir=tmp_path / "data", output_dir=tmp_path / "out")

    assert default.output_dir == tmp_path / "output"
    assert default.data_dir == tmp_path / "env_data"
    assert given.data_dir == tmp_path / "data"
    assert list(tmp_path.iterdir()) == []


def test_delineator_config_coerces_string_paths_and_normalizes_output_format(tmp_path):
    """
    DelineatorConfig converts its inputs to standard types.

    Checks three conversions:
    - string paths become pathlib.Path
    - ".GeoJSON" becomes "geojson" (leading dot dropped, lowercased)
    - integer values for float options become floats
    """
    data_dir = tmp_path / "data"
    output_dir = tmp_path / "outputs"

    config = DelineatorConfig(
        data_dir=str(data_dir),
        output_dir=str(output_dir),
        output_format=".GeoJSON",
        fill_area_max=2,
        search_dist=1,
        simplify_tolerance=0,
        stream_threshold_km2=30,
    )

    assert config.data_dir == data_dir
    assert config.output_dir == output_dir
    assert isinstance(config.data_dir, Path)
    assert isinstance(config.output_dir, Path)
    assert config.output_format == "geojson"
    assert config.fill_area_max == 2.0
    assert config.search_dist == 1.0
    assert config.simplify_tolerance == 0.0
    assert config.stream_threshold_km2 == 30.0


# Every option annotated bool. custom_data_dir is too, but it isn't an
# option: it follows from data_dir.
_BOOL_FIELDS = sorted(f.name for f in dataclasses.fields(DelineatorConfig) if f.type is bool and f.init)


def test_bool_fields_are_all_the_boolean_options():
    """The list the test below runs over has every boolean option, so a new one can't go untested."""
    assert _BOOL_FIELDS == ["auto_download", "cache", "calc_area", "clean", "fill", "high_res", "outlets",
                            "rivers", "round_coordinates", "simplify", "smooth", "snapping", "verbose"]


@pytest.mark.parametrize("field_name", _BOOL_FIELDS)
def test_delineator_config_rejects_non_bool_boolean_fields(field_name):
    """
    Boolean options reject non-bool values such as "yes" with a TypeError.

    A truthy string would otherwise quietly switch an option on. Runs once for
    each option annotated bool, so an option added later without the check
    fails here.
    """
    kwargs = {field_name: "yes"}

    with pytest.raises(TypeError, match=f"{field_name} must be a bool"):
        DelineatorConfig(**kwargs)


@pytest.mark.parametrize(
    ("kwargs", "error_type", "message"),
    [
        ({"data_dir": 123}, TypeError, "data_dir must be a pathlib.Path or string"),
        ({"output_dir": 123}, TypeError, "output_dir must be a pathlib.Path or string"),
        ({"fill_area_max": "big"}, TypeError, "fill_area_max must be a number"),
        ({"fill_area_max": True}, TypeError, "fill_area_max must be a number, not bool"),
        ({"fill_area_max": -1}, ValueError, "fill_area_max must be greater than or equal to 0"),
        ({"num_stream_orders": 1.5}, TypeError, "num_stream_orders must be an int"),
        ({"num_stream_orders": 0}, ValueError, "num_stream_orders must be greater than or equal to 1"),
        ({"search_dist": True}, TypeError, "search_dist must be a number, not bool"),
        ({"search_dist": 0}, ValueError, r"search_dist \(in km\) must be greater than 0"),
        ({"search_dist": 100}, ValueError, r"search_dist \(in km\) must be less than or equal to 50"),
        ({"simplify_tolerance": True}, TypeError, "simplify_tolerance must be a number, not bool"),
        ({"simplify_tolerance": -0.1}, ValueError, "simplify_tolerance must be greater than or equal to 0"),
        ({"stream_threshold_km2": 0}, ValueError, "stream_threshold_km2 must be greater than 0"),
        ({"stream_threshold_km2": 60000}, ValueError, "must be less than or equal to 50000"),
        ({"output_format": "definitely_not_supported"}, ValueError, "Unsupported output_format"),
        ({"output_format": 5}, TypeError, "output_format must be a string"),
        ({"num_stream_orders": True}, TypeError, "num_stream_orders must be an int"),
        ({"fill_area_max": math.nan}, ValueError, "fill_area_max must be a finite number"),
        ({"search_dist": math.nan}, ValueError, "search_dist must be a finite number"),
        ({"simplify_tolerance": math.inf}, ValueError, "simplify_tolerance must be a finite number"),
        ({"stream_threshold_km2": math.nan}, ValueError, "stream_threshold_km2 must be a finite number"),
    ],
)
def test_delineator_config_validation_errors(kwargs, error_type, message):
    """
    Invalid option values raise the right error type with a helpful message.

    Each case sets one bad value. Wrong types raise TypeError, and values out
    of range raise ValueError. bool is rejected for numeric options even though
    it is a subclass of int in Python. NaN, which passes every comparison-based
    range check, and infinity are rejected too.
    """
    with pytest.raises(error_type, match=message):
        DelineatorConfig(**kwargs)


@pytest.mark.parametrize(("kwargs", "error_type", "message"), [
    ({"search_dist": -3}, ValueError, r"search_dist \(in km\) must be greater than 0"),
    ({"rivers": "no"}, TypeError, "rivers must be a bool"),
    ({"fill_area_max": math.nan}, ValueError, "fill_area_max must be a finite number"),
    ({"output_dir": 123}, TypeError, "output_dir must be a pathlib.Path or string"),
])
def test_delineator_config_checks_options_changed_later(tmp_path, kwargs, error_type, message):
    """
    An option changed after the config is made gets the same checks as at construction.

    The README shows configs being changed and reused. Before 3.0.0, a later
    value wasn't checked at all. The old value stays when the new one is rejected.
    """
    config = DelineatorConfig(output_dir=tmp_path)
    (name, value), = kwargs.items()
    old_value = getattr(config, name)

    with pytest.raises(error_type, match=message):
        setattr(config, name, value)

    assert getattr(config, name) == old_value


def test_delineator_config_converts_paths_changed_later(monkeypatch, tmp_path):
    """
    A path set after the config is made becomes a Path, and a data_dir becomes custom.

    Before 3.0.0, config.output_dir = "out" stored a string, so write_outputs
    failed with an AttributeError, and a data_dir set later wasn't marked as
    custom, so files downloaded into a version subfolder of it.
    """
    monkeypatch.delenv("DELINEATOR_DATA_DIR", raising=False)
    config = DelineatorConfig(output_dir=tmp_path)
    assert config.custom_data_dir is False

    config.output_dir = str(tmp_path / "out")
    config.data_dir = str(tmp_path / "data")

    assert config.output_dir == tmp_path / "out"
    assert config.data_dir == tmp_path / "data"
    assert config.custom_data_dir is True

    config.data_dir = None
    assert config.data_dir == DelineatorConfig().data_dir
    assert config.custom_data_dir is False

    square = gpd.GeoDataFrame(geometry=[Polygon([(0, 0), (1, 0), (1, 1)])], crs="EPSG:4326")
    write_outputs(square, None, None, config)
    assert (tmp_path / "out" / "watershed.gpkg").exists()


def test_replace_keeps_the_data_dir_layout(monkeypatch, tmp_path):
    """
    dataclasses.replace() keeps whether the data directory is the versioned default or custom.

    replace() passes the resolved data_dir back to the constructor. Before
    3.0.0, a copy of a default config was then marked custom, and looked for
    the data files outside the version subfolder, so it downloaded them again.
    A data_dir equal to the default is the default, with its layout.
    """
    monkeypatch.delenv("DELINEATOR_DATA_DIR", raising=False)
    default = DelineatorConfig(output_dir=tmp_path)
    custom = DelineatorConfig(output_dir=tmp_path, data_dir=tmp_path / "data")
    monkeypatch.setenv("DELINEATOR_DATA_DIR", str(tmp_path / "env_data"))
    from_env = DelineatorConfig(output_dir=tmp_path)
    monkeypatch.delenv("DELINEATOR_DATA_DIR")

    for config in (default, custom):
        copied = dataclasses.replace(config, rivers=False)
        assert (copied.data_dir, copied.custom_data_dir) == (config.data_dir, config.custom_data_dir)
    assert default.custom_data_dir is False and custom.custom_data_dir is True

    # The platform default given explicitly is the default too, versioned
    explicit = DelineatorConfig(output_dir=tmp_path, data_dir=str(default.data_dir))
    assert explicit.custom_data_dir is False

    monkeypatch.setenv("DELINEATOR_DATA_DIR", str(tmp_path / "env_data"))
    copied = dataclasses.replace(from_env, rivers=False)
    assert (copied.data_dir, copied.custom_data_dir) == (tmp_path / "env_data", True)


@pytest.mark.parametrize(("value", "expected"), [
    ("false", False), ("FALSE", False), ("false ", False), (" 0", False), ("no", False), ("Off", False),
    ("true", True), ("1", True), ("yes", True), ("ON ", True), ("", True), ("   ", True),
])
def test_auto_download_env_var_ignores_case_and_spaces(monkeypatch, value, expected):
    """
    DELINEATOR_AUTO_DOWNLOAD is read without case or surrounding spaces, and blank means unset.

    On Windows, `set DELINEATOR_AUTO_DOWNLOAD=false && delineate ...` keeps the
    space before &&. Before 3.0.0, "false " left downloads on, as did "no".
    """
    monkeypatch.setenv("DELINEATOR_AUTO_DOWNLOAD", value)

    assert DelineatorConfig().auto_download is expected


def test_auto_download_env_var_turns_downloads_off_for_an_unknown_value(monkeypatch, caplog):
    """A value that isn't true or false turns downloads off, with a warning: they can be several GB."""
    monkeypatch.setenv("DELINEATOR_AUTO_DOWNLOAD", "disabled")

    with caplog.at_level("WARNING", logger="delineator.settings"):
        assert DelineatorConfig().auto_download is False
    assert "DELINEATOR_AUTO_DOWNLOAD='disabled'" in caplog.text


def test_output_dir_env_var_ignores_surrounding_spaces(monkeypatch, tmp_path):
    """DELINEATOR_OUTPUT_DIR is stripped like DELINEATOR_DATA_DIR, and a blank value means unset."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DELINEATOR_OUTPUT_DIR", f"  {tmp_path / 'out'}  ")
    assert DelineatorConfig().output_dir == tmp_path / "out"

    monkeypatch.setenv("DELINEATOR_OUTPUT_DIR", "   ")
    assert DelineatorConfig().output_dir == tmp_path / "output"


def test_delineator_config_treats_data_dir_env_var_as_custom(monkeypatch, tmp_path):
    """
    A data_dir taken from DELINEATOR_DATA_DIR counts as custom, so it uses the flat layout.

    The spaces around the path are stripped: they are easy to pick up when
    setting an environment variable, for example when copying a path.
    """
    monkeypatch.setenv("DELINEATOR_DATA_DIR", f"  {tmp_path}  ")

    config = DelineatorConfig()

    assert config.custom_data_dir is True
    assert config.data_dir == tmp_path


def test_delineator_config_ignores_whitespace_only_data_dir_env_var(monkeypatch, tmp_path):
    """
    A DELINEATOR_DATA_DIR containing only spaces is unset: the data directory is the platform default.

    The platform default is a folder in tmp_path, which must not be created.
    """
    platform_dir = tmp_path / "platform"
    monkeypatch.setattr("delineator.settings.user_data_dir", lambda *a, **k: str(platform_dir))
    monkeypatch.setenv("DELINEATOR_DATA_DIR", "   ")

    config = DelineatorConfig()

    assert config.custom_data_dir is False
    assert config.data_dir == platform_dir
    assert not platform_dir.exists()


def test_delineator_config_expands_a_leading_tilde_in_paths(monkeypatch, tmp_path):
    """
    A leading ~ in data_dir or output_dir is the home directory, as it is in DELINEATOR_DATA_DIR.

    Before, "~/out" was a folder named "~" in the working directory. The home
    directory is tmp_path here: Windows looks up USERPROFILE, and the others HOME.
    """
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))

    config = DelineatorConfig(data_dir="~/gis/data", output_dir=Path("~", "out"))
    assert config.data_dir == tmp_path / "gis" / "data"
    assert config.output_dir == tmp_path / "out"

    config.output_dir = "~/later"
    assert config.output_dir == tmp_path / "later"


@pytest.mark.parametrize("name", ["data_dir", "output_dir"])
@pytest.mark.parametrize("blank", ["", "  "])
def test_delineator_config_rejects_a_blank_path(name, blank):
    """A blank data_dir or output_dir is an error: Path("") would quietly be the working directory."""
    with pytest.raises(ValueError, match=f"{name} is blank"):
        DelineatorConfig(**{name: blank})


@pytest.mark.parametrize(("typo", "hint"), [
    ("highres", " Did you mean 'high_res'?"),
    ("stream_threshold", " Did you mean 'stream_threshold_km2'?"),
    ("colour", ""),
])
def test_delineator_config_rejects_a_misspelled_option(typo, hint):
    """
    Setting an option that doesn't exist is an AttributeError that suggests the nearest option.

    Before, config.highres = False added an attribute that nothing read, and
    the delineation ran in high-res mode without a word.
    """
    config = DelineatorConfig()

    with pytest.raises(AttributeError) as excinfo:
        setattr(config, typo, False)

    assert str(excinfo.value) == f"DelineatorConfig has no option {typo!r}.{hint}"
    assert not hasattr(config, typo)


def test_delineator_config_custom_data_dir_follows_data_dir_only(tmp_path):
    """custom_data_dir can't be set by hand; it changes with data_dir, and copies keep it."""
    config = DelineatorConfig(data_dir=tmp_path)

    with pytest.raises(AttributeError, match="Set data_dir instead"):
        config.custom_data_dir = False

    assert config.custom_data_dir is True
    assert dataclasses.replace(config).custom_data_dir is True
    config.data_dir = None
    assert config.custom_data_dir is False


def test_delineator_config_uses_output_dir_environment_variable(monkeypatch, tmp_path):
    """
    DelineatorConfig takes its default output_dir from DELINEATOR_OUTPUT_DIR.
    """
    output_dir = tmp_path / "env-output"
    monkeypatch.setenv("DELINEATOR_OUTPUT_DIR", str(output_dir))

    config = DelineatorConfig()

    assert config.output_dir == output_dir


def test_validate_outlet_coordinates_accepts_valid_float_coordinates():
    """
    Valid coordinates are returned unchanged, in (lat, lng) order.
    """
    assert _validate_outlet_coordinates(45.0, -120.0) == (45.0, -120.0)


@pytest.mark.parametrize(
    ("lat", "lng", "error_type", "message"),
    [
        (math.inf, -120.0, ValueError, "Latitude must be finite"),
        (45.0, math.nan, ValueError, "Longitude must be finite"),
        (-60.0, -120.0, ValueError, "Latitude must be greater than -60"),
        (85.0, -120.0, ValueError, "Latitude must be less than 85"),
        (45.0, -180.0, ValueError, "Longitude must be greater than -180"),
        (45.0, 180.0, ValueError, "Longitude must be less than 180"),
    ],
)
def test_validate_outlet_coordinates_rejects_invalid_coordinates(lat, lng, error_type, message):
    """
    Infinite, NaN and out-of-range coordinates raise ValueError with a message naming the problem.

    delineate() accepts latitudes between -60 and 85 and longitudes between
    -180 and 180, all exclusive, so each boundary value must be rejected.
    """
    with pytest.raises(error_type, match=message):
        _validate_outlet_coordinates(lat, lng)


def test_close_holes_fills_all_polygon_holes_when_area_max_is_zero():
    """
    With area_max_km2=0, _close_holes fills every hole in a Polygon.

    0 is the special value meaning "fill all holes, whatever their size". The
    result must be the outer ring alone, with the full area of the square.
    """
    polygon_with_hole = Polygon(
        shell=[(0, 0), (5, 0), (5, 5), (0, 5)],
        holes=[[(1, 1), (2, 1), (2, 2), (1, 2)]],
    )

    result = _close_holes(polygon_with_hole, area_max_km2=0)

    assert isinstance(result, Polygon)
    assert len(result.interiors) == 0
    assert result.area == 25



def test_close_holes_applies_to_each_polygon_in_multipolygon():
    """
    _close_holes fills holes in every part of a MultiPolygon and keeps all the parts.
    """
    polygon_with_hole = Polygon(
        shell=[(0, 0), (5, 0), (5, 5), (0, 5)],
        holes=[[(1, 1), (2, 1), (2, 2), (1, 2)]],
    )
    polygon_without_hole = Polygon([(10, 10), (12, 10), (12, 12), (10, 12)])
    multipolygon = MultiPolygon([polygon_with_hole, polygon_without_hole])

    result = _close_holes(multipolygon, area_max_km2=0)

    assert isinstance(result, MultiPolygon)
    assert len(result.geoms) == 2
    assert all(len(poly.interiors) == 0 for poly in result.geoms)


def test_ring_area_km2_approximates_equatorial_square():
    """
    _ring_area_km2 gives roughly the right area for a 1° square at the equator.

    At the equator, a degree is about the same distance in either direction,
    so the area should be close to KM_PER_DEGREE squared. This checks the
    degrees-to-km² conversion that _close_holes uses to compare holes with
    area_max_km2.
    """
    ring = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)]).exterior

    # A 1° x 1° square near the equator is about KM_PER_DEGREE² in km²
    assert _ring_area_km2(ring) == pytest.approx(KM_PER_DEGREE ** 2, rel=0.01)


def test_close_holes_keeps_holes_larger_than_area_max_km2():
    """
    With a positive area_max_km2, only holes at or below that size are filled.

    The polygon has one hole of about 0.3 km² and one of about 12,000 km². With
    a 1 km² limit, the small one must be filled and the large one kept exactly
    as it was.
    """
    # Near the equator, a 0.005° square hole is ~0.3 km²; a 1° square is ~12,000 km²
    small_hole = [(0.2, 0.2), (0.205, 0.2), (0.205, 0.205), (0.2, 0.205)]
    large_hole = [(1, 1), (2, 1), (2, 2), (1, 2)]
    polygon = Polygon(
        shell=[(0, 0), (3, 0), (3, 3), (0, 3)],
        holes=[small_hole, large_hole],
    )

    result = _close_holes(polygon, area_max_km2=1.0)

    assert len(result.interiors) == 1
    assert Polygon(result.interiors[0]).equals(Polygon(large_hole))


def test_close_holes_drops_a_part_inside_a_filled_hole():
    """
    A part of a MultiPolygon that lies in a filled hole of another part goes, and one in a kept hole stays.

    A raster cell that touches the rest of a watershed only at a corner is a
    part of its own, and it can be inside a hole. Up to delineator 3.0.0 it was kept when
    the hole was filled. The result was invalid, and its area counted twice.
    """
    donut = Polygon([(0, 0), (3, 0), (3, 3), (0, 3)], holes=[[(1, 1), (2, 1), (2, 2), (1, 2)]])
    island = Polygon([(1.2, 1.2), (1.5, 1.2), (1.5, 1.5), (1.2, 1.5)])
    beside = Polygon([(5, 5), (6, 5), (6, 6), (5, 6)])
    multipolygon = MultiPolygon([donut, island, beside])

    filled = _close_holes(multipolygon, area_max_km2=0)

    assert isinstance(filled, MultiPolygon)
    assert filled.is_valid
    assert len(filled.geoms) == 2
    assert filled.area == pytest.approx(9 + 1)
    # The hole is about 12,000 km², so with a 1 km² limit it and the island stay
    assert _close_holes(multipolygon, area_max_km2=1.0).equals(multipolygon)


@pytest.mark.parametrize("area_max_km2", [0, 1.0])
def test_close_holes_returns_the_same_object_with_nothing_to_fill(area_max_km2):
    """With no hole to fill, _close_holes returns its input itself, so delineate() can tell if it filled any."""
    square = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])
    pair = MultiPolygon([square, Polygon([(5, 5), (6, 5), (6, 6), (5, 6)])])

    assert _close_holes(square, area_max_km2) is square
    assert _close_holes(pair, area_max_km2) is pair


def test_close_holes_rejects_unsupported_geometry_type():
    """
    _close_holes raises ValueError for geometry that isn't a Polygon or MultiPolygon.
    """
    line = LineString([(0, 0), (1, 1)])

    with pytest.raises(ValueError, match="Unsupported geometry type"):
        _close_holes(line, area_max_km2=0)


def test_write_outputs_parquet_writes_one_file_per_layer(tmp_path):
    """
    For parquet output, write_outputs writes each layer to <layer>_<id>.parquet.

    A regression once passed a tuple instead of a path to to_parquet. Needs
    the optional pyarrow (delineator[parquet]), so the test is skipped
    without it. The files must read back with the same geometry and CRS.
    """
    pytest.importorskip("pyarrow")
    square = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])
    watershed_gdf = gpd.GeoDataFrame({"area": [1.0]}, geometry=[square], crs="EPSG:4326")
    rivers_gdf = gpd.GeoDataFrame(geometry=[LineString([(0, 0), (1, 1)])], crs="EPSG:4326")
    config = DelineatorConfig(output_dir=tmp_path, output_format="parquet", round_coordinates=False)

    write_outputs(watershed_gdf, rivers_gdf, None, config, id="test")

    assert sorted(p.name for p in tmp_path.iterdir()) == ["rivers_test.parquet", "watershed_test.parquet"]
    result = gpd.read_parquet(tmp_path / "watershed_test.parquet")
    assert result.crs == watershed_gdf.crs
    assert result.geometry.iloc[0].equals(square)
    assert result["area"].tolist() == [1.0]


@pytest.mark.parametrize("output_format", ["parquet", "geoparquet"])
def test_config_parquet_without_pyarrow_raises_with_install_hint(no_pyarrow, output_format):
    """Choosing parquet without pyarrow fails when the config is made, before any delineation runs."""
    with pytest.raises(ImportError, match=r'pip install "delineator\[parquet\]"'):
        DelineatorConfig(output_format=output_format)


def test_changing_output_format_to_parquet_without_pyarrow_raises_with_install_hint(no_pyarrow, tmp_path):
    """
    Changing output_format to parquet after the config is made checks for pyarrow, as the constructor does.

    Before 3.0.0, only write_outputs caught it, after the delineation.
    The format stays as it was.
    """
    config = DelineatorConfig(output_dir=tmp_path, output_format="gpkg")

    with pytest.raises(ImportError, match=r'pip install "delineator\[parquet\]"'):
        config.output_format = "parquet"
    assert config.output_format == "gpkg"


def _precise_square_gdf():
    """A one-row GeoDataFrame whose corner coordinates have 7 decimal places."""
    square = Polygon([(0.1234567, 0.1234567), (1.1234567, 0.1234567),
                      (1.1234567, 1.1234567), (0.1234567, 1.1234567)])
    return gpd.GeoDataFrame(geometry=[square], crs="EPSG:4326")


def test_write_outputs_rounds_copies_not_inputs(tmp_path):
    """
    With round_coordinates=True, the file is rounded but the caller's GeoDataFrame is not.

    Writes a square with 7-decimal coordinates to a GeoPackage, then checks
    that the written layer is rounded to 6 decimals while the GeoDataFrame
    passed in still has its original coordinates.
    """
    watershed_gdf = _precise_square_gdf()
    config = DelineatorConfig(output_dir=tmp_path, output_format="gpkg", round_coordinates=True)

    write_outputs(watershed_gdf, None, None, config)

    # set_precision may start the ring at a different vertex, so compare the corners as a set
    written = gpd.read_file(tmp_path / "watershed.gpkg", layer="watershed")
    written_corners = {(round(x, 9), round(y, 9)) for x, y in written.geometry.iloc[0].exterior.coords}
    assert written_corners == {(0.123457, 0.123457), (1.123457, 0.123457),
                               (1.123457, 1.123457), (0.123457, 1.123457)}
    assert watershed_gdf.geometry.iloc[0].exterior.coords[0] == (0.1234567, 0.1234567)


def test_write_outputs_keeps_precision_when_round_coordinates_false(tmp_path):
    """
    With round_coordinates=False, write_outputs writes the coordinates unrounded.

    A regression once rounded to 6 decimals regardless of the setting.
    """
    config = DelineatorConfig(output_dir=tmp_path, output_format="gpkg", round_coordinates=False)

    write_outputs(_precise_square_gdf(), None, None, config)

    written = gpd.read_file(tmp_path / "watershed.gpkg", layer="watershed")
    assert written.geometry.iloc[0].exterior.coords[0] == (0.1234567, 0.1234567)


def test_write_outputs_gpkg_replaces_layers_from_an_earlier_run(tmp_path):
    """
    Writing a GeoPackage again leaves out the layers that weren't written this time.

    GDAL replaces a GeoPackage's layers one at a time, so before 3.0.0 a run
    with rivers=False, or for a coastal outlet with no rivers, kept the rivers
    and outlets from an earlier run in the same file, beside the new watershed.
    """
    config = DelineatorConfig(output_dir=tmp_path, output_format="gpkg")
    first = _precise_square_gdf()
    second = gpd.GeoDataFrame({"area": [2.0]}, geometry=[Polygon([(0, 0), (2, 0), (2, 2), (0, 2)])],
                              crs="EPSG:4326")
    rivers_gdf = gpd.GeoDataFrame(geometry=[LineString([(0, 0), (1, 1)])], crs="EPSG:4326")
    outlets_gdf = gpd.GeoDataFrame(geometry=[Point(0, 0)], crs="EPSG:4326")

    write_outputs(first, rivers_gdf, outlets_gdf, config, id="x")
    write_outputs(second, None, None, config, id="x")

    output_path = tmp_path / "watershed_x.gpkg"
    assert gpd.list_layers(output_path)["name"].tolist() == ["watershed"]
    assert gpd.read_file(output_path, layer="watershed")["area"].tolist() == [2.0]


def test_write_outputs_with_all_layers_none_writes_nothing(tmp_path, caplog):
    """
    When the watershed, rivers and outlets are all None, write_outputs logs a warning and writes no files.

    This is what delineate() returns when it fails, so passing its result
    straight to write_outputs must not raise.
    """
    config = DelineatorConfig(output_dir=tmp_path, output_format="gpkg")

    with caplog.at_level("WARNING", logger="delineator.util"):
        write_outputs(None, None, None, config)

    assert list(tmp_path.iterdir()) == []
    assert "Nothing to write" in caplog.text


def test_write_outputs_kml_writes_one_file_per_layer(tmp_path):
    """
    For KML output, write_outputs writes each layer to <layer>_<id>.kml, and the files read back.

    KML is a supported output format that no other test writes.
    """
    square = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])
    watershed_gdf = gpd.GeoDataFrame(geometry=[square], crs="EPSG:4326")
    outlets_gdf = gpd.GeoDataFrame(geometry=[Point(0.5, 0)], crs="EPSG:4326")
    config = DelineatorConfig(output_dir=tmp_path, output_format="kml")

    write_outputs(watershed_gdf, None, outlets_gdf, config, id="x")

    assert sorted(p.name for p in tmp_path.iterdir()) == ["outlets_x.kml", "watershed_x.kml"]
    written = gpd.read_file(tmp_path / "watershed_x.kml")
    assert len(written) == 1
    assert written.geometry.iloc[0].normalize().equals_exact(square.normalize(), tolerance=1e-9)
    assert gpd.read_file(tmp_path / "outlets_x.kml").geometry.iloc[0].equals(Point(0.5, 0))


def _all_layers():
    """A square watershed, a river and an outlet, as write_outputs' first three arguments."""
    return (
        gpd.GeoDataFrame(geometry=[Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])], crs="EPSG:4326"),
        gpd.GeoDataFrame(geometry=[LineString([(0, 0), (1, 1)])], crs="EPSG:4326"),
        gpd.GeoDataFrame(geometry=[Point(0, 0)], crs="EPSG:4326"),
    )


@pytest.mark.parametrize(("output_format", "expected"), [
    ("gpkg", ["watershed.gpkg"]),
    ("geojson", ["watershed.geojson", "outlets.geojson", "rivers.geojson"]),
])
def test_write_outputs_returns_the_paths_written(tmp_path, output_format, expected):
    """write_outputs returns each file it wrote, the watershed first, so the CLI can list them."""
    config = DelineatorConfig(output_dir=tmp_path, output_format=output_format)

    paths = write_outputs(*_all_layers(), config)

    assert paths == [tmp_path / name for name in expected]
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(expected)


@pytest.mark.parametrize(("output_format", "expected"), [
    ("gpkg", ["kamo.gpkg"]),
    ("geojson", ["kamo.geojson", "kamo_outlets.geojson", "kamo_rivers.geojson"]),
    ("shp", ["kamo.shp", "kamo_outlets.shp", "kamo_rivers.shp"]),
])
def test_write_outputs_name_names_the_files(tmp_path, output_format, expected):
    """
    name= names the GeoPackage, or the watershed's file with the other layers' files beside it.

    This is how `delineate -o kamo.geojson` names its files. The layers must
    read back from the files their names say they hold.
    """
    config = DelineatorConfig(output_dir=tmp_path, output_format=output_format)

    paths = write_outputs(*_all_layers(), config, name="kamo")

    assert paths == [tmp_path / name for name in expected]
    if output_format == "gpkg":
        assert sorted(gpd.list_layers(paths[0])["name"]) == ["outlets", "rivers", "watershed"]
    else:
        geom_types = [gpd.read_file(path).geom_type.iloc[0] for path in paths]
        assert geom_types == ["Polygon", "Point", "LineString"]


def test_write_outputs_name_with_a_flow_path_names_its_file(tmp_path):
    """A flow path on its own takes the name itself, as the watershed does, not kamo_flowpath."""
    path = gpd.GeoDataFrame(geometry=[LineString([(0, 0), (1, 1)])], crs="EPSG:4326")
    config = DelineatorConfig(output_dir=tmp_path, output_format="geojson")

    assert write_outputs(flowpath_gdf=path, config=config, name="route") == [tmp_path / "route.geojson"]


@pytest.mark.parametrize(("output_format", "first", "second", "third"), [
    ("gpkg", ["watershed.gpkg"], ["watershed_2.gpkg"], ["watershed_3.gpkg"]),
    ("geojson", ["watershed.geojson", "outlets.geojson", "rivers.geojson"],
     ["watershed_2.geojson", "outlets_2.geojson", "rivers_2.geojson"],
     ["watershed_3.geojson", "outlets_3.geojson", "rivers_3.geojson"]),
])
def test_write_outputs_without_overwrite_numbers_the_next_files(tmp_path, output_format, first, second, third):
    """
    With overwrite=False, existing files are left as they are, and the outputs get the next free number.

    This is what `delineate --point` does when it chooses the name itself.
    The first file must still hold the first watershed.
    """
    config = DelineatorConfig(output_dir=tmp_path, output_format=output_format)
    watershed_gdf, rivers_gdf, outlets_gdf = _all_layers()
    bigger = gpd.GeoDataFrame(geometry=[Polygon([(0, 0), (2, 0), (2, 2), (0, 2)])], crs="EPSG:4326")

    for watershed, expected in ((watershed_gdf, first), (bigger, second), (bigger, third)):
        paths = write_outputs(watershed, rivers_gdf, outlets_gdf, config, overwrite=False)
        assert paths == [tmp_path / name for name in expected]

    layer = {"layer": "watershed"} if output_format == "gpkg" else {}
    written = gpd.read_file(tmp_path / first[0], **layer)
    assert written.geometry.iloc[0].equals(watershed_gdf.geometry.iloc[0])


def test_write_outputs_without_overwrite_numbers_all_of_a_calls_files_alike(tmp_path):
    """
    With one file per layer, if any of a call's files is taken, all of them get the same number.

    So rivers_2.geojson always goes with watershed_2.geojson, and an earlier
    run's rivers are never left beside this run's watershed.
    """
    config = DelineatorConfig(output_dir=tmp_path, output_format="geojson")
    (tmp_path / "outlets_x.geojson").write_text("taken")

    paths = write_outputs(*_all_layers(), config, id="x", overwrite=False)

    assert [p.name for p in paths] == ["watershed_x_2.geojson", "outlets_x_2.geojson", "rivers_x_2.geojson"]
    assert (tmp_path / "outlets_x.geojson").read_text() == "taken"


def test_write_outputs_with_overwrite_replaces_the_file(tmp_path):
    """With overwrite=True, the default, a file of the same name is replaced, not numbered."""
    config = DelineatorConfig(output_dir=tmp_path, output_format="gpkg")
    watershed_gdf, rivers_gdf, outlets_gdf = _all_layers()

    write_outputs(watershed_gdf, rivers_gdf, outlets_gdf, config, name="kamo")
    paths = write_outputs(watershed_gdf, None, None, config, name="kamo")

    assert paths == [tmp_path / "kamo.gpkg"]
    assert [p.name for p in tmp_path.iterdir()] == ["kamo.gpkg"]
    assert gpd.list_layers(tmp_path / "kamo.gpkg")["name"].tolist() == ["watershed"]


@pytest.mark.parametrize(("kwargs", "message"), [
    ({"name": "kamo", "id": "x"}, "a name or an id, not both"),
    ({"name": ""}, "must be a file name with no folder"),
    ({"name": "   "}, "must be a file name with no folder"),
    ({"name": str(Path("sub", "kamo"))}, "must be a file name with no folder"),
])
def test_write_outputs_rejects_a_name_with_an_id_or_a_folder(tmp_path, kwargs, message):
    """A name with an id, a blank name, or one with a folder is a ValueError, and nothing is written."""
    config = DelineatorConfig(output_dir=tmp_path / "out")

    with pytest.raises(ValueError, match=message):
        write_outputs(*_all_layers(), config, **kwargs)

    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("value", ["USGS:01646500", "a/b", "a\\b", "what?", "tab\there"])
@pytest.mark.parametrize("argument", ["id", "name"])
def test_write_outputs_rejects_characters_that_cant_be_in_a_file_name(tmp_path, argument, value):
    """
    An id or a name that can't be in a file name is a ValueError, and nothing is written.

    Up to delineator 3.0.0, only the command line checked ids. From Python on Windows,
    id="USGS:01646500" returned a path as if all was well, but the watershed
    went to a hidden stream of an empty file named watershed_USGS.
    """
    config = DelineatorConfig(output_dir=tmp_path / "out")

    with pytest.raises(ValueError, match="file name"):
        write_outputs(*_all_layers(), config, **{argument: value})

    assert not (tmp_path / "out").exists()


def test_write_outputs_accepts_a_numeric_id(tmp_path):
    """An id can be an int, as the type hint says, and it goes in the file name."""
    paths = write_outputs(_all_layers()[0], id=6401070, config=DelineatorConfig(output_dir=tmp_path))

    assert paths == [tmp_path / "watershed_6401070.gpkg"]


@pytest.mark.parametrize("output_format", ["geojson", "shp", "kml", "parquet"])
@pytest.mark.parametrize(("naming", "main"), [({"id": "x"}, "watershed_x"), ({"name": "kamo"}, "kamo"), ({}, "watershed")])
def test_write_outputs_replacing_a_watershed_deletes_its_old_rivers_and_outlets(tmp_path, output_format, naming, main):
    """
    With one file per layer, the last run's rivers and outlets don't stay beside a watershed written without them.

    This is the same rule as for a GeoPackage. A run with rivers=False, or
    for a coastal outlet, left the old rivers there up to delineator 3.0.0. Every file of a
    shapefile must go, not only the .shp.
    """
    if output_format == "parquet":
        pytest.importorskip("pyarrow")
    config = DelineatorConfig(output_dir=tmp_path, output_format=output_format)
    watershed_gdf, rivers_gdf, outlets_gdf = _all_layers()
    write_outputs(watershed_gdf, rivers_gdf, outlets_gdf, config, **naming)
    write_outputs(watershed_gdf, rivers_gdf, outlets_gdf, config, id="other")

    write_outputs(watershed_gdf, None, None, config, **naming)

    mine = {p.name for p in tmp_path.iterdir() if "other" not in p.name}
    assert {name.split(".")[0] for name in mine} == {main}
    # Another watershed's files are left alone
    assert {p.stem for p in tmp_path.iterdir() if "other" in p.name} == {"watershed_other", "rivers_other", "outlets_other"}


def test_write_outputs_deletes_nothing_if_the_new_watershed_cant_be_written(tmp_path, monkeypatch):
    """
    The old rivers and outlets go only after the new watershed is written.

    On Windows, a watershed file that is open in QGIS can't be replaced. The
    old set must then stay whole.
    """
    config = DelineatorConfig(output_dir=tmp_path, output_format="geojson")
    layers = _all_layers()
    write_outputs(*layers, config, id="x")
    before = {p.name: p.read_bytes() for p in tmp_path.iterdir()}

    def locked(*args, **kwargs):
        raise PermissionError("the file is open in another program")

    monkeypatch.setattr(gpd.GeoDataFrame, "to_file", locked)
    with pytest.raises(PermissionError):
        write_outputs(layers[0], config=config, id="x")

    assert len(before) == 3
    assert {p.name: p.read_bytes() for p in tmp_path.iterdir()} == before


def test_write_outputs_keeps_the_files_it_has_no_reason_to_replace(tmp_path):
    """
    Old layers are deleted only with the watershed they went with.

    A flow path with the same id has a file of its own, from another run
    (`delineate --flowpath`). Rivers with no watershed beside them aren't
    from a run that is being replaced. And overwrite=False deletes nothing.
    """
    config = DelineatorConfig(output_dir=tmp_path, output_format="geojson")
    watershed_gdf, rivers_gdf, outlets_gdf = _all_layers()

    def names():
        return sorted(p.name for p in tmp_path.iterdir())

    write_outputs(rivers_gdf=rivers_gdf, config=config, id="x")
    write_outputs(watershed_gdf, config=config, id="x")
    assert names() == ["rivers_x.geojson", "watershed_x.geojson"]

    write_outputs(flowpath_gdf=rivers_gdf, config=config, id="x")
    assert names() == ["flowpath_x.geojson", "rivers_x.geojson", "watershed_x.geojson"]

    write_outputs(watershed_gdf, config=config, id="x", overwrite=False)
    assert names() == ["flowpath_x.geojson", "rivers_x.geojson", "watershed_x.geojson", "watershed_x_2.geojson"]

    write_outputs(watershed_gdf, config=config, id="x")
    assert names() == ["flowpath_x.geojson", "watershed_x.geojson", "watershed_x_2.geojson"]


def test_write_outputs_kml_cuts_shapes_at_180(tmp_path):
    """
    A watershed or river that runs past -180 or 180 is cut there in a KML file, with each part on its own side.

    KML longitudes must be between -180 and 180. GDAL wraps the vertices past
    that one by one, which stretched the shape around the globe. The other
    formats keep it in one piece.
    """
    watershed_gdf = gpd.GeoDataFrame({"area_km2": [1.0]}, geometry=[box(-182, 66, -179, 67)], crs="EPSG:4326")
    rivers_gdf = gpd.GeoDataFrame({"comid": [1, 2]}, crs="EPSG:4326", geometry=[
        LineString([(178, 66.5), (181, 66.5)]), LineString([(178, 66.2), (179, 66.2)])])

    for output_format in ("kml", "geojson"):
        config = DelineatorConfig(output_dir=tmp_path, output_format=output_format)
        paths = write_outputs(watershed_gdf, rivers_gdf, config=config)
        watershed, rivers = (gpd.read_file(path) for path in paths)
        if output_format == "geojson":
            assert watershed.geometry.iloc[0].bounds == (-182, 66, -179, 67)
            continue
        assert watershed.geometry.iloc[0].equals(MultiPolygon([box(178, 66, 180, 67), box(-180, 66, -179, 67)]))
        assert rivers.geometry.iloc[0].equals(MultiLineString([[(178, 66.5), (180, 66.5)], [(-180, 66.5), (-179, 66.5)]]))
        assert rivers.geometry.iloc[1].equals(rivers_gdf.geometry.iloc[1])

    # The caller's data is untouched
    assert watershed_gdf.geometry.iloc[0].bounds == (-182, 66, -179, 67)


def test_earth_radius():
    """
    earth_radius gives the nominal radius with no latitude, and the WGS84 radius at a latitude, in m or km.

    The WGS84 radius is the equatorial radius at the equator and the polar
    radius at the poles.
    """
    assert earth_radius() == 6371000
    assert earth_radius(unit="km") == 6371
    assert earth_radius(0) == pytest.approx(6378137)
    assert earth_radius(90) == pytest.approx(6356752)
    assert earth_radius(-90, unit="km") == pytest.approx(6356.752)
    radii = earth_radius([0, 45, 90])
    assert radii.shape == (3,)
    assert radii[0] > radii[1] > radii[2]


@pytest.mark.parametrize("lat", [0, -0.1, 30, 45, 64.7, -80])
def test_pixel_area_is_the_area_on_the_wgs84_ellipsoid(lat):
    """
    pixel_area matches the area of the same pixel on the WGS84 ellipsoid, as pyproj measures it.

    MERIT Hydro measures its drainage areas on the ellipsoid too. Delineator
    3.0.0 used the geocentric radius for both sides of the pixel, 0.67% too
    much at the equator, which put streams draining 24.9 km² over MERIT-Basins'
    25 km² reach threshold.
    """
    res = 1 / 1200  # MERIT Hydro's 3 arcseconds
    lons = [0, res, res, 0]
    lats = [lat - res / 2, lat - res / 2, lat + res / 2, lat + res / 2]
    geod_km2 = abs(Geod(ellps="WGS84").polygon_area_perimeter(lons, lats)[0]) / 1e6

    assert pixel_area(lat, res, res) == pytest.approx(geod_km2, rel=1e-6)


def test_pixel_area():
    """
    pixel_area gives a pixel's area in km², and shrinks with cos(latitude).

    With no longitude resolution, the pixel is square. At the equator, a
    3-arcsecond MERIT pixel is about 92.8 m wide and 92.1 m tall.
    """
    res = 1 / 1200  # MERIT Hydro's 3 arcseconds

    assert pixel_area(0, res, None) == pytest.approx(0.0928 * 0.0921, rel=1e-3)
    assert pixel_area(0, res, None) == pixel_area(0, res, res)
    assert pixel_area(0, res, 2 * res) == pytest.approx(2 * pixel_area(0, res, None))
    # Half as wide at 60°, and the ellipsoid's radii of curvature are about 1% longer there
    assert pixel_area(60, res, None) == pytest.approx(0.505 * pixel_area(0, res, None), rel=0.001)
    assert pixel_area(-60, res, None) == pytest.approx(pixel_area(60, res, None))
