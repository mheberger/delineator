"""
delineator: Global Watershed Delineation with Python and data from
MERIT-Hydro and MERIT-Basins

Matthew Heberger, with Claude code starting from version 2.0 in May 2026

Formerly a collection of Python scripts, rewritten as a Python package

"""

import logging
from array import array
from collections import OrderedDict
from contextlib import closing
from itertools import product
from pathlib import Path
from typing import Any
import geopandas as gpd
import shapely
from pyproj import Geod
from shapely.ops import substring, unary_union
from shapely.geometry import LineString, Point
from shapely.geometry.base import BaseGeometry
import sqlite3
import threading
import warnings

from delineator.constants import (
    MEGABASINS_DB_FILE,
    MERIT_REACH_THRESHOLD_KM2,
    VALID_MEGABASINS,
    ROUNDING_DECIMALS,
    KM_PER_DEGREE,
)
from delineator.data import _find_data_file
from delineator.util import _validate_outlet_coordinates, _close_holes, _get_polygon_area
from delineator.spatial import _data_longitude, _from_data_longitudes, _point_in_polygon_analysis
from delineator.queries import get_upstream_comids, get_home_unit_catchment_geom_and_area, get_hierarchical_basins, \
    get_upstream_geometries, get_rivers, get_upstream_area, get_downstream_reaches, get_reach_geometry, \
    _is_coastal_catchment, _is_sink_catchment
from delineator.merit_detailed import _drainage_between, _NoRasterData, _split_catchment, _trace_flow_path
from delineator.settings import DelineatorConfig
from delineator.smoothing import _smooth_river_geometry, _smooth_watershed_geometry

logger = logging.getLogger(__name__)

# Cache used when config.cache=True. Unit catchment comids are globally
# unique (the megabasin is encoded in the first two digits), and the home
# comid fully determines the set of upstream catchments, so the comid alone
# is a sufficient cache key. The cache is bounded because dissolved
# geometries can be large; it assumes one set of data files per process
# (call clear_cache() if you switch data directories mid-session).
_CACHE: OrderedDict[tuple[str, int], Any] = OrderedDict()
_CACHE_MAXSIZE = 64

# The web app delineates on several threads at once, all sharing _CACHE.
# Each read or write takes the lock: without it, another thread can evict a
# key between _cache_get's get() and move_to_end(), which raises KeyError.
_CACHE_LOCK = threading.Lock()


def clear_cache() -> None:
    """Empty the upstream-catchment cache (see ``DelineatorConfig.cache``)."""
    with _CACHE_LOCK:
        _CACHE.clear()


def _cache_get(key: tuple[str, int]) -> Any | None:
    """Return the cached value for *key* and mark it most recently used, or None on a miss."""
    with _CACHE_LOCK:
        value = _CACHE.get(key)
        if value is not None:
            _CACHE.move_to_end(key)
    return value


def _cache_put(key: tuple[str, int], value: Any) -> None:
    """Store *value* under *key*, evicting the least recently used entries past ``_CACHE_MAXSIZE``."""
    with _CACHE_LOCK:
        _CACHE[key] = value
        while len(_CACHE) > _CACHE_MAXSIZE:
            _CACHE.popitem(last=False)


def _get_upstream_catchments(basins_db_conn: sqlite3.Connection, home_unit_catchment: int,
                             use_cache: bool) -> tuple[list[int], dict | None]:
    """
    Return ``(upstream_unit_catchments, basins_dict)`` for the home unit
    catchment: the recursive-CTE traversal of the drainage network and the
    hierarchical grouping of the result, optionally cached.
    """
    key = ('upstream', int(home_unit_catchment))
    if use_cache:
        cached = _cache_get(key)
        if cached is not None:
            logger.info(f"Using cached upstream catchments for unit catchment "
                        f"{home_unit_catchment}")
            cached_ids, basins_dict = cached
            return list(cached_ids), basins_dict

    upstream_unit_catchments = get_upstream_comids(basins_db_conn, int(home_unit_catchment))
    basins_dict = None
    if len(upstream_unit_catchments) > 1:
        basins_dict = get_hierarchical_basins(basins_db_conn, upstream_unit_catchments[1:])

    if use_cache:
        # Store the comids as an int64 array: 8 bytes each, in one block. As a
        # list, each comid is a separate Python int of about 36 bytes, and a
        # cache full of large watersheds then fragments memory badly.
        _cache_put(key, (array('q', upstream_unit_catchments), basins_dict))

    return upstream_unit_catchments, basins_dict


def _get_upstream_union(basins_db_path: Path, home_unit_catchment: int, basins_dict: dict,
                        use_cache: bool) -> BaseGeometry:
    """
    Fetch the upstream catchment geometries and dissolve them into a single
    (Multi)Polygon, optionally caching the result. This is the most expensive
    vector operation in the pipeline, and it depends only on the home unit
    catchment, so repeated delineations with outlets in the same unit
    catchment can reuse it. The union never includes the home catchment
    itself; the caller merges in the home geometry (split or whole).
    """
    key = ('union', int(home_unit_catchment))
    if use_cache:
        cached = _cache_get(key)
        if cached is not None:
            logger.info(f"Using cached upstream geometry for unit catchment "
                        f"{home_unit_catchment}")
            return cached

    upstream_polygons = get_upstream_geometries(basins_db_path, basins_dict)
    union = unary_union(upstream_polygons)  # ← This is the slowest operation in the pipeline
    # and the one that we have tried to optimize with the "heirarchical nested aggregation" of catchments into 4 levels

    if use_cache:
        _cache_put(key, union)

    return union


# What verbose=True changed, so that verbose=False can undo it: the console
# handler it added, if any, and the "delineator" logger's level before.
_verbose_handler: logging.Handler | None = None
_level_before_verbose: int | None = None

# trace_downstream's warning when the point has no flow path
_NO_FLOW_PATH = ("No flow path to trace from this point: the water there flows "
                 "straight into the sea or an inland sink.")


class _CatchmentReaches:
    """
    The river reach of the unit catchment containing a point, for the raster
    walk in trace_downstream (``catchment_reach`` in _trace_flow_path).

    The walk asks about every cell it crosses, so the unit catchment and its
    reach are kept while the cells are inside it. Catchment boundaries run
    along pixel edges, so a cell center is inside exactly one.

    Attributes
    ----------
    comid : int or None
        The unit catchment of the last point asked about, or None if no unit
        catchment contains it.
    """

    def __init__(self, basins_db_conn: sqlite3.Connection, basins_db_path: Path, config: DelineatorConfig):
        self._conn = basins_db_conn
        self._db_path = basins_db_path
        self._config = config
        self._polygon = None
        self._reach = None
        self.comid: int | None = None

    def __call__(self, x: float, y: float) -> BaseGeometry | None:
        if self._polygon is None or not shapely.contains_xy(self._polygon, x, y):
            self._look_up(x, y)
        return self._reach

    def reach_outlet(self) -> tuple[float, float] | None:
        """
        The (lng, lat) of the last cell of the current reach inside its unit catchment.

        The reach's ``uparea`` in the river database is the drainage area of
        this cell. The reach is stored from its downstream end, and usually
        starts one cell past this one, in the next unit catchment, where the
        next reach begins. That cell drains the other tributaries too. None
        if there is no reach, or none of its vertices is in the catchment.
        """
        if self._reach is None:
            return None
        for x, y in shapely.get_coordinates(self._reach):
            if shapely.contains_xy(self._polygon, x, y):
                return float(x), float(y)
        return None

    def _look_up(self, x: float, y: float) -> None:
        """Find the unit catchment that contains (x, y), and its reach."""
        self.comid = _point_in_polygon_analysis(self._conn, Point(x, y), table='l0_basins',
                                                id_col='comid', search_dist_km=None)
        self._polygon = self._reach = None
        if self.comid is None:
            return
        self._polygon, _ = get_home_unit_catchment_geom_and_area(self._db_path, self.comid)
        shapely.prepare(self._polygon)
        # Coastal and sink catchments have no reach of their own
        if not (_is_coastal_catchment(self.comid) or _is_sink_catchment(self.comid)):
            self._reach = get_reach_geometry(self.comid, self._config)
            if self._reach is not None:
                shapely.prepare(self._reach)


def _handlers_above(log: logging.Logger) -> list[logging.Handler]:
    """The handlers that a record from *log* reaches, following propagation up to the root."""
    handlers = []
    current = log
    while current is not None:
        handlers.extend(current.handlers)
        if not current.propagate:
            break
        current = current.parent
    return handlers


def _enable_verbose_logging(config: DelineatorConfig) -> None:
    """
    Show the package's INFO messages if ``config.verbose`` is True, and stop if it is False.

    verbose=True lowers the "delineator" logger's level to INFO. The messages
    go to whatever handlers the program has set up. Only if there are none
    is a console handler added, so each message is printed once. Every call
    to delineate() or trace_downstream() applies its own config's setting:
    verbose=False undoes what verbose=True did, so one verbose call doesn't
    leave INFO messages on for the rest of the process. A level that the
    program set itself is left alone.
    """
    global _verbose_handler, _level_before_verbose
    pkg_logger = logging.getLogger("delineator")

    if config.verbose:
        if pkg_logger.getEffectiveLevel() > logging.INFO:
            _level_before_verbose = pkg_logger.level
            pkg_logger.setLevel(logging.INFO)
        # A NullHandler prints nothing, so it doesn't count as logging set up
        others = [h for h in _handlers_above(pkg_logger)
                  if h is not _verbose_handler and not isinstance(h, logging.NullHandler)]
        if others and _verbose_handler is not None:
            # The program has set up logging since: its handlers print the messages
            pkg_logger.removeHandler(_verbose_handler)
            _verbose_handler = None
        elif not others and _verbose_handler is None:
            _verbose_handler = logging.StreamHandler()
            _verbose_handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
            pkg_logger.addHandler(_verbose_handler)
        return

    if _level_before_verbose is not None:
        if pkg_logger.level == logging.INFO:
            pkg_logger.setLevel(_level_before_verbose)
        _level_before_verbose = None
    if _verbose_handler is not None:
        pkg_logger.removeHandler(_verbose_handler)
        _verbose_handler = None


def _find_megabasin(point: Point, config: DelineatorConfig) -> int | None:
    """
    Return the ID of the megabasin containing *point* (within ``config.search_dist`` km), or None.

    The longitude of *point* is between -180 and 180. The outline of a
    megabasin that continues past 180° has longitudes above 180 there (see
    spatial._data_longitude), so a point in the western hemisphere is looked
    up 360° farther east too.
    """
    points = [point] if point.x >= 0 else [point, Point(point.x + 360, point.y)]
    megabasin = None
    with closing(sqlite3.connect(MEGABASINS_DB_FILE)) as megabasins_db_conn:
        # Try both longitudes for a megabasin that contains the point before
        # looking for one nearby: at the Bering Strait, Alaska may be near a
        # point in Russia
        for search_dist, candidate in product((None, config.search_dist), points):
            megabasin = _point_in_polygon_analysis(megabasins_db_conn, candidate, table='megabasins',
                                                   geom_col='geometry', id_col='basin',
                                                   search_dist_km=search_dist)
            if megabasin is not None:
                break
    if megabasin not in VALID_MEGABASINS:
        return None
    return megabasin


def _warn_failed(task: str, lat: float, lng: float, megabasin: int | None, error: Exception) -> None:
    """
    Log why delineate() or trace_downstream() failed, when an exception stopped it.

    Most often a data file is damaged, as after an interrupted copy (delineator
    checks the files it downloads itself). The traceback goes to the
    DEBUG level, for finding a bug.
    """
    # rasterio's own message can be only "Read failed. See previous exception for details."
    cause = f" ({error.__cause__})" if error.__cause__ is not None else ""
    advice = ""
    # What sqlite3, rasterio and pyogrio (a RuntimeError) raise for a file they can't read
    if megabasin is not None and isinstance(error, (sqlite3.Error, OSError, RuntimeError)):
        advice = (f"\nOne of the data files for megabasin {megabasin} (basins{megabasin}.db, rivers{megabasin}.db, "
                  f"flowdir{megabasin}.tif, accum{megabasin}.tif) may be damaged or incomplete. If so, "
                  f"delete it and download it again.")
    logger.warning(f"Could not {task} {lat}, {lng}. {type(error).__name__}: {error}{cause}{advice}")
    logger.debug("Traceback:", exc_info=error)


def delineate(lat: float, lng: float, config: DelineatorConfig | None = None) -> tuple[
    gpd.GeoDataFrame | None,  # watershed
    gpd.GeoDataFrame | None,  # rivers
    gpd.GeoDataFrame | None,  # outlets
]:
    """
    Delineate the watershed upstream of an outlet point.

    Parameters
    ----------
    lat, lng : float
        Coordinates of the outlet point in decimal degrees (EPSG:4326).
        Note the order: latitude first.
    config : DelineatorConfig, optional
        Configuration object. If not provided, one is created with default
        settings. The object is not modified, so it can be reused across calls.

    Returns
    -------
    watershed : GeoDataFrame or None
        A single-row GeoDataFrame with the watershed boundary polygon, in
        EPSG:4326. In high-res mode it has ``outlet_lat`` and ``outlet_lng``
        columns with the snapped outlet. When ``config.calc_area`` is True it
        has an ``area_km2`` column with the watershed's area, and when
        ``config.fill`` is also True, a ``filled_area`` column with the part of
        that area (km²) added by filling holes.
        None if the watershed could not be delineated.
    rivers : GeoDataFrame or None
        The river reaches within the watershed. None if ``config.rivers`` is
        False, or if there are no rivers (e.g. in coastal catchments).
    outlets : GeoDataFrame or None
        Point features for the requested outlet and, in high-res mode, the
        snapped outlet, distinguished by the ``type`` column (``"requested"``
        or ``"snapped"``). None if ``config.outlets`` is False.

    Notes
    -----
    This function does not raise on failure. If the watershed cannot be
    delineated (invalid coordinates, an outlet over the ocean, missing or
    damaged data files, a failed snap), it logs a warning and returns
    ``(None, None, None)``.

    Missing data files for the outlet's megabasin are downloaded on first use
    unless ``config.auto_download`` is False.

    Examples
    --------
    >>> from delineator import delineate, DelineatorConfig
    >>> watershed, rivers, outlets = delineate(64.71072, -21.60337)
    >>> watershed, _, _ = delineate(64.71072, -21.60337,
    ...                             DelineatorConfig(rivers=False, outlets=False))
    """
    if config is None:
        config = DelineatorConfig()

    _enable_verbose_logging(config)

    # Step 1: Validate the input coordinates (before opening any resources)
    try:
        lat, lng = _validate_outlet_coordinates(lat, lng)
    except Exception as e:
        logger.warning(f"ERROR: Invalid coordinates: {e}")
        return None, None, None

    print(f"Delineating watershed for outlet: {lat}, {lng}")

    megabasin = None
    try:
        # Step 2: Determine the megabasin
        megabasin = _find_megabasin(Point(lng, lat), config)
        if megabasin is None:
            logger.warning("The requested outlet is not in any megabasin. Check that it is over land. "
                           "Maybe you flipped the lat/lng?")
            return None, None, None

        logger.info(f"Your watershed is in megabasin {megabasin}")
        data_lng = _data_longitude(lng, megabasin)
        results = _delineate_in_megabasin(megabasin, lat, data_lng, config)
        if data_lng != lng:
            results = tuple(_from_data_longitudes(gdf) for gdf in results)
        return results
    except Exception as e:
        # Deliberately broad: a bad file must not stop a program partway through a list of outlets
        _warn_failed("delineate the watershed for outlet", lat, lng, megabasin, e)
        return None, None, None


def _delineate_in_megabasin(megabasin: int, lat: float, lng: float, config: DelineatorConfig) -> tuple[
    gpd.GeoDataFrame | None, gpd.GeoDataFrame | None, gpd.GeoDataFrame | None,
]:
    """
    The rest of delineate(), once the outlet's megabasin is known.

    Unlike delineate(), it lets exceptions through, such as those from reading
    a damaged data file. It takes and returns longitudes as in the megabasin's
    data files (see spatial._data_longitude).
    """
    requested_outlet = Point(lng, lat)
    high_res = config.high_res

    # Step 3: Determine the unit catchment of the outlet
    basins_db_file = f'basins{megabasin}.db'
    basins_db_path = _find_data_file(basins_db_file, config)
    if basins_db_path is None:
        logger.warning(f"Could not load unit catchment database: {basins_db_file}")
        return None, None, None
    # The connection is scoped to the queries that need it, so the database
    # file is closed (and unlocked) before the heavier geometry work begins.
    with closing(sqlite3.connect(basins_db_path)) as basins_db_conn:
        home_unit_catchment = _point_in_polygon_analysis(basins_db_conn, requested_outlet, table='l0_basins',
                                                         id_col='comid',
                                                         search_dist_km=config.search_dist)

        # If the outlet is not in any unit catchment, return None
        if home_unit_catchment is None:
            logger.warning("The requested outlet is not in any unit catchment. Check that it is over land.")
            return None, None, None

        logger.info(f"Your watershed is in unit catchment {home_unit_catchment}")

        # Step 4: Get the collection of upstream catchments while the
        # connection is open: the comid list, and for a non-singleton the
        # hierarchical nested set of catchments used in Step 6.
        upstream_unit_catchments, basins_dict = _get_upstream_catchments(
            basins_db_conn, home_unit_catchment, config.cache)
        is_singleton = len(upstream_unit_catchments) == 1

    # A coastal unit catchment drains straight to the sea. Nothing flows into
    # it, and the rivers database has no record of it. A sink catchment that
    # no reach ends in, a small closed basin, likewise has no reach of its own
    # and nothing flowing in.
    is_coastal = _is_coastal_catchment(home_unit_catchment)
    no_reach = is_coastal or (_is_sink_catchment(home_unit_catchment) and is_singleton)

    # Get the upstream area of the home unit catchment based on the rivers database
    upstream_area = None if is_coastal else get_upstream_area(int(home_unit_catchment), config)

    # Step 5: Split the home unit catchment at the outlet
    # First, get the home unit catchment geometry as a shapely Polygon
    home_unit_catchment_polygon, home_catchment_area = get_home_unit_catchment_geom_and_area(basins_db_path,
                                                                                             home_unit_catchment)
    if high_res:
        # Perform the split - returns the portion of the home catchment upstream of the outlet using raster methods.
        # Also reports whether the outlet is on the home catchment's river reach. If it is not (it is on a
        # small tributary within the home catchment), none of the upstream unit catchments drain to it.
        try:
            split_catchment_polygon, lat_snapped, lon_snapped, on_mainstem = _split_catchment(
                megabasin, lat, lng, home_unit_catchment_polygon, config, no_reach=no_reach,
                has_inflow=not is_singleton)
        except _NoRasterData as e:
            logger.warning(f"{e} The watershed is delineated in low-res mode instead: it includes the "
                           "whole unit catchment of the outlet, even the part downstream of it.")
            high_res = False

    if high_res:
        if split_catchment_polygon is None:
            return None, None, None

        if lat_snapped is None or lon_snapped is None:
            return None, None, None

        if config.calc_area:
            split_catchment_area = _get_polygon_area(split_catchment_polygon)

    else:
        split_catchment_polygon = None

    # Step 6: Find the set of upstream catchments
    # For a singleton unit catchment (no upstream neighbors),
    # the watershed is just the split home catchment; otherwise
    # we assemble it from the set of upstream unit catchments.
    #
    # inflow_area is the drainage area (km²) entering the home catchment from the
    # upstream catchments that drain to the outlet, or None if unknown. By
    # default that is every upstream catchment: the upstream area at the home
    # catchment's outlet minus the home catchment itself.
    if is_coastal:
        inflow_area = 0.0
    elif upstream_area is None:
        inflow_area = None
    else:
        inflow_area = upstream_area - home_catchment_area

    if is_singleton:
        # In high-res mode, a failed split has already returned above. Low-res
        # mode does no split, so the watershed is the whole home catchment.
        watershed_polygon = split_catchment_polygon if high_res else home_unit_catchment_polygon
    elif high_res and not on_mainstem:
        # Nothing upstream drains to the outlet: it lies on a small tributary
        # inside the home catchment (or off the river network, with snapping
        # disabled). The watershed is just the local split.
        logger.warning(
            "None of the upstream unit catchments drain to this outlet: it lies on a "
            "small tributary or off the river network within its unit catchment. "
            "Returning only the local catchment above the outlet. Raise "
            "stream_threshold_km2 (or move the outlet onto a larger river) to "
            "delineate the full upstream watershed."
        )
        upstream_unit_catchments = [home_unit_catchment]
        inflow_area = 0.0
        watershed_polygon = split_catchment_polygon

    else:
        # Step 7: Merge and dissolve the polygons. basins_dict, the
        # hierarchical nested set of catchments, was fetched in Step 4 while
        # the basins database connection was open. The union covers only the
        # upstream catchments; the home catchment geometry (split in
        # high-res mode, whole in low-res mode) is merged in here.
        upstream_union = _get_upstream_union(basins_db_path, home_unit_catchment,
                                             basins_dict, config.cache)
        home_geom = split_catchment_polygon if high_res else home_unit_catchment_polygon
        watershed_polygon = unary_union([upstream_union, home_geom])

    # Fill interior "donut holes". These appear both in raster-split home
    # catchments (including single-catchment watersheds) and in the gaps between
    # dissolved unit catchments, so filling applies to every watershed.
    if config.fill:
        watershed_polygon = _close_holes(watershed_polygon, config.fill_area_max)

    watershed_gdf = gpd.GeoDataFrame(geometry=[watershed_polygon], crs='epsg:4326')

    # The snapped outlet only exists in high-res mode (the low-res path does no
    # snapping and never defines lat_snapped/lon_snapped).
    if high_res:
        watershed_gdf["outlet_lat"] = round(lat_snapped, 4)
        watershed_gdf["outlet_lng"] = round(lon_snapped, 4)

    # Step 7.5: optionally clean, simplify, and smooth the watershed
    if config.smooth and not config.simplify:
        logger.warning(
            "smooth=True works best together with simplify=True: without "
            "simplification, the smoothed geometry traces the raster "
            "'staircase' instead of removing it."
        )

    if config.simplify:
        tolerance_deg = config.simplify_tolerance / KM_PER_DEGREE
        watershed_gdf.geometry = watershed_gdf.geometry.simplify(
            tolerance=tolerance_deg, preserve_topology=True)

    if config.clean:
        # This is a bit hack-ish, but it seems to work to remove "seams"
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Geometry is in a geographic CRS")
            watershed_gdf.geometry = watershed_gdf.geometry.buffer(0.0001, join_style="mitre").buffer(-0.0001, join_style="mitre")

    # Smoothing runs last, after simplify and clean: it is a cosmetic
    # refinement of whatever boundary the earlier steps settled on.
    if config.smooth:
        watershed_gdf.geometry = watershed_gdf.geometry.apply(_smooth_watershed_geometry)

    # Round coordinates, if requested by the user
    grid_size = 10 ** -ROUNDING_DECIMALS
    if config.round_coordinates:
        watershed_gdf['geometry'] = shapely.set_precision(watershed_gdf['geometry'], grid_size=grid_size)

    # Fill again. A gap can be open to the outside through a slit of almost no
    # width, where the edges of two catchments differ in the last decimals, so
    # it wasn't a hole when the holes were filled. Cleaning and rounding close
    # the slit, which makes it one.
    refilled_area = 0.0
    if config.fill:
        geometry = watershed_gdf.geometry.iloc[0]
        refilled = _close_holes(geometry, config.fill_area_max)
        if refilled is not geometry:
            refilled_area = _get_polygon_area(refilled) - _get_polygon_area(geometry)
            watershed_gdf.geometry = [refilled]

    # Calculate the area of the watershed
    if config.calc_area:
        if inflow_area is None:
            # The rivers database (which stores the pre-computed upstream
            # area) was unavailable or had no record for this catchment;
            # return the watershed without area attributes rather than fail.
            logger.warning("Could not determine the upstream area; "
                           "the watershed is returned without area_km2.")
            watershed_area = None
        elif high_res:
            watershed_area = inflow_area + split_catchment_area
        else:
            # Low-res mode merges in the whole home catchment
            watershed_area = inflow_area + home_catchment_area

        if watershed_area is not None:
            watershed_gdf["area_km2"] = round(watershed_area, 1)

            # watershed_area is the drainage area summed from the source-dataset
            # unit catchments. When fill=True, _close_holes adds the area of the
            # filled interior holes to the polygon, so that sum no longer matches
            # the delivered polygon. area_km2 then reports the polygon's actual
            # area, and filled_area reports how much of it the filling added.
            # The two areas are measured differently, so for a watershed with no
            # holes the polygon can come out a hair smaller than the sum. Filling
            # can only add area, so floor the difference at zero; this also
            # turns a rounded -0.0 into 0.0. The area is measured before
            # simplifying and smoothing, which move the boundary.
            if config.fill:
                filled_polygon_area = _get_polygon_area(watershed_polygon) + refilled_area
                watershed_gdf["area_km2"] = round(filled_polygon_area, 1)
                watershed_gdf["filled_area"] = max(0.0, round(filled_polygon_area - watershed_area, 1))

    # Step 8: Get the rivers if requested by the user
    if config.rivers:
        logger.info("Getting rivers")
        # upstream_unit_catchments was narrowed above to the home catchment
        # alone when the outlet is off its reach, so other reaches are left out.
        # The home reach is not in the split either, so get_rivers returns None.
        rivers_gdf = get_rivers(upstream_unit_catchments, split_catchment_polygon, config)
        if rivers_gdf is not None:
            if config.simplify:
                rivers_gdf.geometry = rivers_gdf.geometry.simplify(
                    tolerance=tolerance_deg, preserve_topology=True)
            # Catmull-Rom must come after simplification (see smoothing.py).
            if config.smooth:
                rivers_gdf.geometry = rivers_gdf.geometry.apply(_smooth_river_geometry)
    else:
        rivers_gdf = None

    # Step 9: Create a GeoDataFrame of the requested and snapped outlet point
    if config.outlets:
        if high_res:
            snapped_outlet = Point(lon_snapped, lat_snapped)
            outlets_gdf = gpd.GeoDataFrame(
                [
                    {'type': 'requested', 'geometry': requested_outlet},
                    {'type': 'snapped', 'geometry': snapped_outlet},
                ],
                crs='EPSG:4326'
            )
        else:
            outlets_gdf = gpd.GeoDataFrame([{'type': 'requested', 'geometry': requested_outlet}], crs='epsg:4326')
    else:
        outlets_gdf = None

    # Round the rivers' coordinates too. rivers_gdf is None when rivers were
    # requested but none exist (e.g. coastal catchments have no river geometries)
    if config.round_coordinates and rivers_gdf is not None:
        rivers_gdf['geometry'] = shapely.set_precision(rivers_gdf['geometry'], grid_size=grid_size)

    return watershed_gdf, rivers_gdf, outlets_gdf


def trace_downstream(lat: float, lng: float, config: DelineatorConfig | None = None) -> gpd.GeoDataFrame | None:
    """
    Trace the flow path downstream from a point to the river mouth or inland sink.

    In high-res mode (``config.high_res``, the default), the path starts at
    the point itself and follows the flow direction raster, one 3-arcsecond
    cell at a time, until it reaches a MERIT-Basins river reach. (If the
    point's own cell is on a reach, the path starts at the cell's center.)
    From there it follows the river network, reach by reach, to the sea or to
    the sink of an endorheic basin. In low-res mode, it skips the raster and
    starts at the upstream end of the river reach in the point's unit
    catchment.

    Parameters
    ----------
    lat, lng : float
        Coordinates of the starting point in decimal degrees (EPSG:4326).
        Note the order: latitude first.
    config : DelineatorConfig, optional
        Configuration object. If not provided, one is created with default
        settings. The options that apply here are ``high_res``,
        ``search_dist``, ``simplify``, ``simplify_tolerance``, ``smooth``,
        ``round_coordinates`` and those for the data files. The object is
        not modified.

    Returns
    -------
    GeoDataFrame or None
        The path as LineStrings in EPSG:4326, one row per segment, in flow
        order. Each line is drawn in the direction of flow. The columns are:

        - ``type``: ``"raster"`` for the segment traced on the flow direction
          raster from the point to the river network (high-res mode only),
          and ``"reach"`` for the MERIT-Basins river reaches. The first reach
          starts where the raster segment joins it.
        - ``comid``: for the raster segment, the unit catchment of the
          starting point; for a reach, its COMID.
        - ``lengthkm``: length of the segment, in km.
        - ``dist_km``: distance along the path from the start to the
          downstream end of the segment, in km. On the last row, it is the
          length of the whole path.
        - ``uparea``: drainage area at the downstream end of the segment,
          in km².
        - ``sorder``: Strahler stream order of the reach; empty (``<NA>``)
          for the raster segment.

        If the raster segment reaches the sea or an inland sink before any
        river reach, as it does from most points in a coastal unit
        catchment, it is the only row. None if the path could not be traced.

    Notes
    -----
    Like ``delineate``, this function does not raise on failure. It logs a
    warning and returns None (invalid coordinates, a point over the ocean,
    missing or damaged data files).

    Missing data files for the point's megabasin are downloaded on first use
    unless ``config.auto_download`` is False.

    Examples
    --------
    >>> from delineator import trace_downstream
    >>> path = trace_downstream(64.71072, -21.60337)
    >>> total_km = path["dist_km"].iloc[-1]
    """
    if config is None:
        config = DelineatorConfig()

    _enable_verbose_logging(config)

    try:
        lat, lng = _validate_outlet_coordinates(lat, lng)
    except Exception as e:
        logger.warning(f"ERROR: Invalid coordinates: {e}")
        return None

    print(f"Tracing the flow path downstream from: {lat}, {lng}")

    megabasin = None
    try:
        megabasin = _find_megabasin(Point(lng, lat), config)
        if megabasin is None:
            logger.warning(
                "The point is not in any megabasin. Check that it is over land. Maybe you flipped the lat/lng?")
            return None
        data_lng = _data_longitude(lng, megabasin)
        path = _trace_downstream_in_megabasin(megabasin, lat, data_lng, config)
        return path if data_lng == lng else _from_data_longitudes(path)
    except Exception as e:
        # Deliberately broad, as in delineate()
        _warn_failed("trace the flow path from", lat, lng, megabasin, e)
        return None


def _trace_downstream_in_megabasin(megabasin: int, lat: float, lng: float,
                                   config: DelineatorConfig) -> gpd.GeoDataFrame | None:
    """
    The rest of trace_downstream(), once the point's megabasin is known.

    It lets exceptions through, and takes and returns longitudes as in the
    megabasin's data files (see spatial._data_longitude).
    """
    start_point = Point(lng, lat)
    high_res = config.high_res

    basins_db_file = f'basins{megabasin}.db'
    basins_db_path = _find_data_file(basins_db_file, config)
    if basins_db_path is None:
        logger.warning(f"Could not load unit catchment database: {basins_db_file}")
        return None

    with closing(sqlite3.connect(basins_db_path)) as basins_db_conn:
        home_unit_catchment = _point_in_polygon_analysis(basins_db_conn, start_point, table='l0_basins',
                                                         id_col='comid', search_dist_km=config.search_dist)
        if home_unit_catchment is None:
            logger.warning("The point is not in any unit catchment. Check that it is over land.")
            return None

        if high_res:
            catchment_reach = _CatchmentReaches(basins_db_conn, basins_db_path, config)
            try:
                walk = _trace_flow_path(megabasin, lat, lng, config, catchment_reach)
            except _NoRasterData as e:
                logger.warning(f"{e} The flow path is traced in low-res mode instead: it starts at the "
                               "upstream end of the river reach in the point's unit catchment.")
                high_res = False

        if high_res:
            if walk is None:
                return None
            raster_coords, raster_uparea, on_reach = walk
            end_catchment = catchment_reach.comid

            # The raster path joins the reach of the unit catchment its last
            # cell is in, usually the home catchment. It ends on no reach at a
            # river mouth, or at an inland sink: sink catchments, where the
            # reaches end, have no reach of their own.
            first_reach = end_catchment if on_reach else None
            reach_outlet = catchment_reach.reach_outlet() if on_reach else None

            # raster_uparea is a pixel count times one pixel's area, which is
            # wrong for a river whose basin spans many latitudes. In a sink
            # that reaches flow into, use their areas in the river database.
            if (end_catchment is not None and _is_sink_catchment(end_catchment)
                    and raster_uparea >= MERIT_REACH_THRESHOLD_KM2):
                sink_uparea = get_upstream_area(end_catchment, config)
                if sink_uparea is not None:
                    raster_uparea = sink_uparea
        else:
            if _is_coastal_catchment(home_unit_catchment) or _is_sink_catchment(home_unit_catchment):
                kind = "Coastal" if _is_coastal_catchment(home_unit_catchment) else "Sink"
                advice = "" if config.high_res else (
                    " Use high_res=True to trace the flow path from this point on the flow direction raster.")
                logger.warning(f"{kind} unit catchments have no river reach, so there is no flow path "
                               f"to trace in low-res mode.{advice}")
                return None
            raster_coords = None
            first_reach = home_unit_catchment

    geod = Geod(ellps="WGS84")

    reach_records = []
    if first_reach is not None:
        reaches = get_downstream_reaches(first_reach, config)
        if reaches is None:
            # get_downstream_reaches has already logged a warning
            return None
        for reach in reaches.itertuples(index=False):
            reach_records.append({
                "type": "reach",
                "comid": int(reach.comid),
                "lengthkm": reach.lengthkm,
                "uparea": reach.uparea,
                "sorder": int(reach.sorder),
                # The river database draws each reach from its downstream end
                "geometry": shapely.reverse(reach.geometry),
            })

        if raster_coords is not None:
            # On a reach, the drainage area comes from the river database too:
            # the reach's, less what joins it below the last raster cell.
            raster_uparea = reach_records[0]["uparea"]
            if reach_outlet is not None and len(raster_coords) > 1:
                raster_uparea -= _drainage_between(megabasin, raster_coords[-1], reach_outlet, config)

            # Start the first reach where the raster path joins it. The join
            # is on a cell center, normally a point on the reach line already,
            # but extend the raster path to the line so the two always meet.
            first_geom = reach_records[0]["geometry"]
            join_point = Point(raster_coords[-1])
            join_dist = first_geom.project(join_point)
            joined_at = first_geom.interpolate(join_dist)
            if joined_at.distance(join_point) > 1e-9:
                raster_coords.append(joined_at.coords[0])
            if first_geom.length - join_dist < 1e-9:
                # It joins at the reach's downstream end; the path goes on from the next reach
                reach_records.pop(0)
            else:
                trimmed = substring(first_geom, join_dist, first_geom.length)
                reach_records[0]["geometry"] = trimmed
                reach_records[0]["lengthkm"] = geod.geometry_length(trimmed) / 1000

    records = []
    if raster_coords is not None and len(raster_coords) > 1:
        raster_line = LineString(raster_coords)
        if raster_line.length > 0:
            records.append({
                "type": "raster",
                "comid": int(home_unit_catchment),
                "lengthkm": geod.geometry_length(raster_line) / 1000,
                "uparea": raster_uparea,
                "sorder": None,
                "geometry": raster_line,
            })
    records.extend(reach_records)
    if not records:
        # The point is on the last cell of a river (its mouth, or the bottom
        # of a sink), or just offshore of a cell that drains straight into the sea.
        logger.warning(_NO_FLOW_PATH)
        return None

    path_gdf = gpd.GeoDataFrame(records, crs='EPSG:4326')
    path_gdf.insert(3, "dist_km", path_gdf["lengthkm"].cumsum().round(2))
    path_gdf["lengthkm"] = path_gdf["lengthkm"].round(2)
    path_gdf["uparea"] = path_gdf["uparea"].round(2)
    path_gdf["sorder"] = path_gdf["sorder"].astype("Int64")

    # The lengths above are measured before these steps change the lines
    if config.simplify:
        tolerance_deg = config.simplify_tolerance / KM_PER_DEGREE
        path_gdf.geometry = path_gdf.geometry.simplify(tolerance=tolerance_deg, preserve_topology=True)
    if config.smooth:
        path_gdf.geometry = path_gdf.geometry.apply(_smooth_river_geometry)
    if config.round_coordinates:
        path_gdf['geometry'] = shapely.set_precision(path_gdf['geometry'], grid_size=10 ** -ROUNDING_DECIMALS)
        # A segment shorter than the rounding is now an empty line: the stub
        # from a point a few cm from the center of a river mouth cell, such as
        # that center rounded to 6 decimals. Its length was rounded to 0 above.
        path_gdf = path_gdf[~path_gdf.geometry.is_empty].reset_index(drop=True)
        if path_gdf.empty:
            logger.warning(_NO_FLOW_PATH)
            return None

    return path_gdf


def downloader(basin: int, data_dir: str | None = None) -> dict | None:
    """
    Download the data files for one megabasin, if not already present.

    Fetches the four files that delineation needs for the megabasin: the
    vector data (unit catchments, rivers) and the raster data (flow
    direction, flow accumulation). Files already on disk are not downloaded
    again. Use this to prepare data ahead of time, for example before
    working offline; otherwise ``delineate`` downloads files on first use.

    Parameters
    ----------
    basin : int
        The megabasin ID, an integer from 11 to 86 (see
        ``constants.VALID_MEGABASINS``). For example, megabasin 56 covers
        Australia.
    data_dir : str, optional
        Directory to download the data files into. If not provided, uses the
        ``DELINEATOR_DATA_DIR`` environment variable if set, and otherwise your
        system's default data directory, for example on Windows:
        C:\\Users\\<username>\\AppData\\Local\\delineator

    Returns
    -------
    dict[str, Path | None] or None
        The local path of each data file, keyed by file type ("Unit catchments",
        "Rivers", "Flow Direction", "Flow Accumulation"). A path is None if that
        file could not be found or downloaded. Returns None if the megabasin ID
        is invalid.

    Examples
    --------
    >>> from delineator import downloader
    >>> paths = downloader(basin=56, data_dir="path/to/data/directory")
    """
    # A data_dir given here is custom (flat), the same as in delineate(), so
    # the files download into it, not into a version subfolder of it
    config = DelineatorConfig(data_dir=data_dir)

    # Check that the megabasin is valid
    if basin not in VALID_MEGABASINS:
        logger.warning(f"Invalid megabasin ID. Must be one of: {VALID_MEGABASINS}")
        return None

    files = {
        "Unit catchments": f"basins{basin}.db",
        "Rivers": f"rivers{basin}.db",
        "Flow Direction": f"flowdir{basin}.tif",
        "Flow Accumulation": f"accum{basin}.tif",
    }

    paths = {}
    for filetype, file in files.items():
        path = _find_data_file(file, config)
        print(f"{filetype} file is at: {path}")
        paths[filetype] = path
    return paths
