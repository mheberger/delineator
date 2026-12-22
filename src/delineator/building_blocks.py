"""
Building blocks: the steps of a delineation, as separate public functions.

**Provisional.** These functions may change in a minor release (3.x), with a
note in the CHANGELOG. ``delineate()``, ``trace_downstream()`` and the rest
of the API in ``delineator/__init__.py`` keep the usual promise of changing
only in a major release.

``delineate()`` runs these steps for you and returns one dissolved
watershed. The building blocks are for programs that need the pieces
themselves, such as the unit catchments of a watershed one by one, or the
part of a unit catchment upstream of a point inside it. Each function finds
(and, unless ``config.auto_download`` is False, downloads) the data files it
needs, and opens and closes its own database connections.

Unit catchments are identified by their MERIT-Basins COMID, an 8-digit
integer whose first two digits are the megabasin, e.g. 27000798. Coordinates
are (lat, lng) in decimal degrees, and geometries are in EPSG:4326.

Geometries keep the longitudes of the data files, so that the pieces of a
watershed always fit together. Megabasin 35 continues past the 180° meridian
into easternmost Russia, with longitudes of 180 to 191 there. The points you
give are between -180 and 180 as everywhere else, e.g. -175 for 185.
``delineate()`` and ``trace_downstream()`` convert their results.

Errors:

- Invalid arguments (coordinates out of range, a number that is not a
  COMID, a COMID that is not in the data) raise ``ValueError`` (or
  ``TypeError`` for arguments of the wrong type).
- A data file that is missing and can't be downloaded raises
  ``FileNotFoundError``.
- A result that does not exist, such as a point over the ocean or an outlet
  that can't be snapped to a stream, returns None and logs a warning with
  the reason.

Example
-------
>>> from delineator.building_blocks import (
...     find_unit_catchment, upstream_catchments, unit_catchments, split_catchment)
>>> comid = find_unit_catchment(64.71072, -21.60337)
>>> comids = upstream_catchments(comid)            # comid first, then those upstream
>>> catchments = unit_catchments(comids)           # one row per unit catchment
>>> split = split_catchment(comid, 64.71072, -21.60337)
>>> split.polygon, split.lat, split.lng, split.on_mainstem
"""

import logging
import operator
import sqlite3
from collections.abc import Iterable
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

import geopandas as gpd
import pandas as pd
from shapely.geometry import MultiPolygon, Point, Polygon

from delineator.constants import VALID_MEGABASINS
from delineator.core import _enable_verbose_logging, _find_megabasin
from delineator.data import _find_data_file
from delineator.merit_detailed import _NoRasterData, _split_catchment
from delineator.queries import (_is_coastal_catchment, _is_sink_catchment,
                                get_home_unit_catchment_geom_and_area, get_upstream_comids)
from delineator.settings import DelineatorConfig
from delineator.spatial import _data_longitude, _point_in_polygon_analysis
from delineator.util import _close_holes, _get_polygon_area, _validate_outlet_coordinates

__all__ = [
    "SplitCatchment",
    "close_holes",
    "find_unit_catchment",
    "polygon_area_km2",
    "river_reaches",
    "split_catchment",
    "unit_catchments",
    "upstream_catchments",
]

logger = logging.getLogger(__name__)

# The columns unit_catchments() and river_reaches() return, besides geometry,
# and their types
_CATCHMENT_COLUMNS = {"comid": "int64", "area_km2": "float64", "nextdown": "int64"}
_REACH_COLUMNS = {"comid": "int64", "lengthkm": "float64", "uparea": "float64", "sorder": "int64",
                  "nextdownid": "int64"}

# COMIDs per query. SQLite caps a statement at 1,000,000 bytes by default, and
# a large watershed has well over 100,000 unit catchments, so the COMIDs are
# read in batches. A batch of 5,000 makes a statement of about 45 kB.
_BATCH_SIZE = 5_000


@dataclass(frozen=True)
class SplitCatchment:
    """
    The part of a unit catchment upstream of an outlet, from ``split_catchment()``.

    Attributes
    ----------
    polygon : shapely Polygon or MultiPolygon
        The part of the unit catchment that drains to the outlet, in EPSG:4326.
        Its edges follow the MERIT-Hydro pixel edges.
    lat, lng : float
        The outlet, snapped to the center of a stream cell (or as given, with
        ``config.snapping`` False).
    on_mainstem : bool
        True if the outlet is on the unit catchment's river reach, so every
        unit catchment upstream drains to it. False if it is on a smaller
        stream inside the unit catchment, which nothing upstream drains to:
        the watershed is then the polygon alone. For a unit catchment that
        nothing drains into (a coastal catchment, or a headwater catchment)
        it makes no difference.
    """
    polygon: Polygon | MultiPolygon
    lat: float
    lng: float
    on_mainstem: bool


def _resolve(config: DelineatorConfig | None) -> DelineatorConfig:
    """The config to use, a default one if None, with its verbose setting applied."""
    if config is None:
        config = DelineatorConfig()
    _enable_verbose_logging(config)
    return config


def _megabasin_of_comid(comid) -> int:
    """
    The megabasin of a unit catchment: the first two digits of its COMID.

    Raises TypeError if *comid* is not an integer, and ValueError if it can't
    be a MERIT-Basins COMID (8 digits, starting with a megabasin ID).
    """
    try:
        value = operator.index(comid)
    except TypeError:
        raise TypeError(f"A COMID must be an integer, not {type(comid).__name__}: {comid!r}") from None
    megabasin = value // 1_000_000
    if not 10_000_000 <= value <= 99_999_999 or megabasin not in VALID_MEGABASINS:
        raise ValueError(f"{comid!r} is not a MERIT-Basins unit catchment COMID: it must have 8 digits, "
                         f"and the first two must be a megabasin ID, e.g. 27000798.")
    return megabasin


def _require_data_file(name: str, config: DelineatorConfig) -> Path:
    """The path of a data file, downloading it if allowed; FileNotFoundError if it can't be had."""
    path = _find_data_file(name, config)
    if path is None:
        # _find_data_file has logged how to get the file
        raise FileNotFoundError(f"Data file {name} is not in {config.data_dir} "
                                f"and could not be downloaded.")
    return Path(path)


def _comids_by_megabasin(comids: Iterable[int]) -> tuple[list[int], dict[int, list[int]]]:
    """The COMIDs as ints without repeats, in order, and the same grouped by megabasin."""
    ordered: list[int] = []
    groups: dict[int, list[int]] = {}
    seen: set[int] = set()
    for value in comids:
        megabasin = _megabasin_of_comid(value)
        comid = operator.index(value)
        if comid not in seen:
            seen.add(comid)
            ordered.append(comid)
            groups.setdefault(megabasin, []).append(comid)
    return ordered, groups


def _read_by_comid(path: Path, layer: str, columns: dict[str, str], comids: list[int],
                   comid_is_fid: bool = False) -> pd.DataFrame:
    """
    Read the rows of *layer* whose comid is in *comids*, in batches.

    In ``rivers``, comid is the INTEGER PRIMARY KEY, which GDAL reads as the
    feature ID rather than as a column; *comid_is_fid* says so.
    """
    fields = [c for c in columns if not (comid_is_fid and c == "comid")]
    frames = []
    for i in range(0, len(comids), _BATCH_SIZE):
        id_list = ", ".join(str(c) for c in comids[i:i + _BATCH_SIZE])
        gdf = gpd.read_file(path, layer=layer, columns=fields, where=f"comid IN ({id_list})",
                            fid_as_index=comid_is_fid)
        if comid_is_fid:
            gdf = gdf.rename_axis("comid").reset_index()
        frames.append(gdf)
    return pd.concat(frames, ignore_index=True)


def _in_order(df: pd.DataFrame, columns: dict[str, str], ordered: list[int]) -> gpd.GeoDataFrame:
    """*df*'s *columns* and geometry, in the order of the COMIDs in *ordered*, in EPSG:4326."""
    position = {comid: i for i, comid in enumerate(ordered)}
    df = df.iloc[df["comid"].map(position).argsort()].reset_index(drop=True)
    data = df[list(columns)].astype(columns)
    return gpd.GeoDataFrame(data, geometry=gpd.GeoSeries(df.geometry.values).set_crs("EPSG:4326",
                                                                                     allow_override=True))


def _empty(columns: dict[str, str]) -> gpd.GeoDataFrame:
    """A GeoDataFrame with *columns* and geometry, and no rows."""
    data = {name: pd.Series(dtype=dtype) for name, dtype in columns.items()}
    return gpd.GeoDataFrame(data, geometry=gpd.GeoSeries([], crs="EPSG:4326"))


def find_unit_catchment(lat: float, lng: float, config: DelineatorConfig | None = None) -> int | None:
    """
    Find the unit catchment that contains a point.

    If no unit catchment contains it, as when the point is just offshore or
    in a gap between unit catchments, the nearest one within
    ``config.search_dist`` km is returned.

    Parameters
    ----------
    lat, lng : float
        The point, in decimal degrees. Note the order: latitude first.
    config : DelineatorConfig, optional
        Sets ``search_dist`` and where the data files are.

    Returns
    -------
    int or None
        The COMID of the unit catchment, or None if the point is not in any
        megabasin or unit catchment, or near enough to one.

    Raises
    ------
    ValueError
        If the coordinates are out of range.
    FileNotFoundError
        If the megabasin's ``basins{NN}.db`` is missing and can't be downloaded.
    """
    config = _resolve(config)
    lat, lng = _validate_outlet_coordinates(lat, lng)
    megabasin = _find_megabasin(Point(lng, lat), config)
    if megabasin is None:
        logger.warning(f"The point {lat}, {lng} is not in any megabasin. Check that it is over land.")
        return None

    point = Point(_data_longitude(lng, megabasin), lat)
    basins_db_path = _require_data_file(f"basins{megabasin}.db", config)
    with closing(sqlite3.connect(basins_db_path)) as conn:
        comid = _point_in_polygon_analysis(conn, point, table="l0_basins", id_col="comid",
                                           search_dist_km=config.search_dist)
    if comid is None:
        logger.warning(f"The point {lat}, {lng} is not in any unit catchment. Check that it is over land.")
        return None
    return int(comid)


def upstream_catchments(comid: int, config: DelineatorConfig | None = None) -> list[int]:
    """
    List a unit catchment and every unit catchment upstream of it.

    Follows the drainage network (``nextdown`` in ``l0_basins``) up from
    *comid*. A coastal unit catchment, or one at the head of a river, has
    nothing upstream.

    Parameters
    ----------
    comid : int
        COMID of the unit catchment.
    config : DelineatorConfig, optional
        Sets where the data files are.

    Returns
    -------
    list[int]
        COMIDs, *comid* first. The order of the rest is not meaningful.

    Raises
    ------
    ValueError
        If *comid* is not a unit catchment in the data.
    FileNotFoundError
        If the megabasin's ``basins{NN}.db`` is missing and can't be downloaded.
    """
    config = _resolve(config)
    megabasin = _megabasin_of_comid(comid)
    basins_db_path = _require_data_file(f"basins{megabasin}.db", config)
    with closing(sqlite3.connect(basins_db_path)) as conn:
        comids = get_upstream_comids(conn, int(comid))
    if not comids:
        raise ValueError(f"There is no unit catchment {comid} in basins{megabasin}.db.")
    return comids


def unit_catchments(comids: Iterable[int], config: DelineatorConfig | None = None) -> gpd.GeoDataFrame:
    """
    Get unit catchments' polygons and attributes.

    Parameters
    ----------
    comids : iterable of int
        COMIDs of the unit catchments, e.g. from ``upstream_catchments()``.
        They may come from more than one megabasin. Repeats are ignored.
    config : DelineatorConfig, optional
        Sets where the data files are.

    Returns
    -------
    GeoDataFrame
        One row per unit catchment, in the order of *comids*, in EPSG:4326,
        with columns:

        - ``comid``: the unit catchment's COMID
        - ``area_km2``: its area, in km²
        - ``nextdown``: the COMID of the unit catchment it drains into, or 0
          at a river mouth, an inland sink, or the coast
        - ``geometry``: its polygon

    Raises
    ------
    ValueError
        If any of *comids* is not a unit catchment in the data.
    FileNotFoundError
        If a ``basins{NN}.db`` is missing and can't be downloaded.
    """
    config = _resolve(config)
    ordered, groups = _comids_by_megabasin(comids)
    if not ordered:
        return _empty(_CATCHMENT_COLUMNS)

    frames = []
    for megabasin, group in groups.items():
        path = _require_data_file(f"basins{megabasin}.db", config)
        frames.append(_read_by_comid(path, "l0_basins", _CATCHMENT_COLUMNS, group))
    gdf = pd.concat(frames, ignore_index=True)

    missing = set(ordered) - set(gdf["comid"])
    if missing:
        listing = ", ".join(str(c) for c in sorted(missing)[:10])
        more = f" and {len(missing) - 10} more" if len(missing) > 10 else ""
        raise ValueError(f"Not unit catchments in the data: {listing}{more}.")
    return _in_order(gdf, _CATCHMENT_COLUMNS, ordered)


def river_reaches(comids: Iterable[int], config: DelineatorConfig | None = None) -> gpd.GeoDataFrame:
    """
    Get the river reaches of unit catchments.

    Each unit catchment of a river has one reach, with the same COMID.
    Coastal unit catchments and the sink catchments added in data v4 have
    none, so they have no row in the result.

    Parameters
    ----------
    comids : iterable of int
        COMIDs of the unit catchments, e.g. from ``upstream_catchments()``.
        They may come from more than one megabasin. Repeats are ignored.
    config : DelineatorConfig, optional
        Sets where the data files are.

    Returns
    -------
    GeoDataFrame
        One row per reach, in the order of *comids*, in EPSG:4326, with
        columns:

        - ``comid``: the COMID of the reach and its unit catchment
        - ``lengthkm``: its length, in km
        - ``uparea``: the drainage area at its downstream end, in km²
        - ``sorder``: its Strahler stream order
        - ``nextdownid``: the COMID of the reach it flows into, or 0
        - ``geometry``: its line, which starts at the downstream end

    Raises
    ------
    ValueError
        If any of *comids* can't be a COMID.
    FileNotFoundError
        If a ``rivers{NN}.db`` is missing and can't be downloaded.
    """
    config = _resolve(config)
    ordered, groups = _comids_by_megabasin(comids)
    if not ordered:
        return _empty(_REACH_COLUMNS)

    frames = []
    for megabasin, group in groups.items():
        path = _require_data_file(f"rivers{megabasin}.db", config)
        frames.append(_read_by_comid(path, "rivers", _REACH_COLUMNS, group, comid_is_fid=True))
    gdf = pd.concat(frames, ignore_index=True)
    if gdf.empty:
        return _empty(_REACH_COLUMNS)
    return _in_order(gdf, _REACH_COLUMNS, ordered)


def split_catchment(comid: int, lat: float, lng: float,
                    config: DelineatorConfig | None = None) -> SplitCatchment | None:
    """
    Find the part of a unit catchment upstream of an outlet inside it.

    This is the raster step of ``delineate()`` in high-res mode. It reads
    the MERIT-Hydro flow direction and accumulation rasters over the unit
    catchment, snaps the outlet to a stream as set by ``config.snapping``,
    ``config.stream_threshold_km2`` and ``config.search_dist``, and traces
    the cells that drain to it. ``config.high_res`` does not apply.

    Parameters
    ----------
    comid : int
        COMID of the unit catchment, e.g. from ``find_unit_catchment()``.
    lat, lng : float
        The outlet, in decimal degrees. Note the order: latitude first.
    config : DelineatorConfig, optional
        Sets the snapping options and where the data files are.

    Returns
    -------
    SplitCatchment or None
        The polygon, the snapped outlet, and whether the outlet is on the
        unit catchment's river reach. None if the outlet can't be snapped,
        the rasters don't cover it, or the raster step fails; a warning
        gives the reason.

    Raises
    ------
    ValueError
        If the coordinates are out of range, or *comid* is not a unit
        catchment in the data.
    FileNotFoundError
        If one of the megabasin's data files is missing and can't be downloaded.
    """
    config = _resolve(config)
    lat, lng = _validate_outlet_coordinates(lat, lng)
    megabasin = _megabasin_of_comid(comid)
    comid = int(comid)
    lng = _data_longitude(lng, megabasin)

    basins_db_path = _require_data_file(f"basins{megabasin}.db", config)
    for name in (f"flowdir{megabasin}.tif", f"accum{megabasin}.tif"):
        _require_data_file(name, config)

    with closing(sqlite3.connect(basins_db_path)) as conn:
        if conn.execute("SELECT 1 FROM l0_basins WHERE comid = ?", (comid,)).fetchone() is None:
            raise ValueError(f"There is no unit catchment {comid} in basins{megabasin}.db.")
        has_inflow = conn.execute("SELECT 1 FROM l0_basins WHERE nextdown = ? LIMIT 1",
                                  (comid,)).fetchone() is not None

    # As in delineate(): a unit catchment with no river reach that nothing
    # drains into has no stream as large as the default threshold, so the
    # outlet may snap to the cell that drains the most instead.
    no_reach = _is_coastal_catchment(comid) or (_is_sink_catchment(comid) and not has_inflow)

    polygon, _ = get_home_unit_catchment_geom_and_area(basins_db_path, comid)
    try:
        split, lat_snap, lng_snap, on_mainstem = _split_catchment(megabasin, lat, lng, polygon, config,
                                                                  no_reach=no_reach, has_inflow=has_inflow)
    except _NoRasterData as e:
        logger.warning(f"{e} The unit catchment can't be split there.")
        return None
    if split is None or lat_snap is None or lng_snap is None:
        return None
    return SplitCatchment(polygon=split, lat=float(lat_snap), lng=float(lng_snap),
                          on_mainstem=bool(on_mainstem))


def polygon_area_km2(geom: Polygon | MultiPolygon) -> float:
    """
    The area of a polygon in EPSG:4326, in km².

    Measured in a Lambert azimuthal equal-area projection centered on the
    polygon, which is accurate anywhere on Earth, as ``delineate()`` does.
    """
    if not isinstance(geom, Polygon | MultiPolygon):
        raise TypeError(f"Expected a shapely Polygon or MultiPolygon, not {type(geom).__name__}")
    if geom.is_empty:
        return 0.0
    return float(_get_polygon_area(geom))


def close_holes(geom: Polygon | MultiPolygon, area_max_km2: float) -> Polygon | MultiPolygon:
    """
    Fill the small holes inside a polygon in EPSG:4326.

    Watersheds and unit catchments built from MERIT-Hydro pixels often have
    "donut holes", from a single pixel to much larger. This is the filling
    ``delineate()`` does with ``config.fill``.

    Parameters
    ----------
    geom : shapely Polygon or MultiPolygon
        The geometry, in EPSG:4326.
    area_max_km2 : float
        Fill the holes of this area or smaller, in km², and keep the larger
        ones. 0 fills every hole.

    Returns
    -------
    shapely Polygon or MultiPolygon
        The geometry with the holes filled, of the same type as *geom*.
    """
    if not isinstance(geom, Polygon | MultiPolygon):
        raise TypeError(f"Expected a shapely Polygon or MultiPolygon, not {type(geom).__name__}")
    area_max_km2 = float(area_max_km2)
    if not area_max_km2 >= 0:
        raise ValueError(f"area_max_km2 must be 0 or more, not {area_max_km2}")
    return _close_holes(geom, area_max_km2)
