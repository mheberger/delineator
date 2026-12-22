"""
Performs detailed raster-based watershed delineation with `pysheds`,
but only inside of a *single* unit catchment.
"""
import os
import logging
import math
from collections.abc import Callable
import numpy as np
import rasterio
import shapely
from numpy import floor, ceil
from pysheds.grid import Grid
from rasterio.windows import Window
from shapely.geometry import LineString, MultiLineString, Point, Polygon, MultiPolygon, shape
from shapely import wkb

from delineator.constants import DIRMAP, EARTH_RADIUS_KM, KM_PER_DEGREE, MERIT_REACH_THRESHOLD_KM2, FDIR_NODATA
from delineator.data import _find_data_file
from delineator.settings import DelineatorConfig
from delineator.spatial import _search_box_degrees
from delineator.util import pixel_area

logger = logging.getLogger(__name__)

# Row and column steps to the next cell for each D8 code, in DIRMAP order:
# N, NE, E, SE, S, SW, W, NW. Rows count down from the north.
_D8_STEPS = dict(zip(DIRMAP, ((-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0), (1, -1), (0, -1), (-1, -1)),
                     strict=True))

# _trace_flow_path reads the rasters in windows reaching this many pixels past
# the current cell on each side: about nine of the 256 x 256 tiles.
_WALK_MARGIN_PX = 256


class _NoRasterData(Exception):
    """
    The rasters have no data where a split or a flow path needs them.

    Since data version v5, the rasters cover every unit catchment, but users may
    have older ones in their own data folder. In v4, those for megabasin 35
    (easternmost Russia) end at 180° and 50° N, and some islands are blank or
    left out. There, delineate() and trace_downstream() do without the rasters,
    as with high_res=False. The message is a full sentence for their warning.
    """


def _cell_centers_and_distances(rows: np.ndarray, cols: np.ndarray, affine, lat: float,
                                lng: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Centers of the given cells, ``affine * (col + 0.5, row + 0.5)``, and their
    haversine distances in km from (lat, lng). Returns ``(y, x, dist_km)``.
    """
    x_ctr = affine.c + (cols + 0.5) * affine.a
    y_ctr = affine.f + (rows + 0.5) * affine.e

    phi1 = np.deg2rad(lat)
    phi2 = np.deg2rad(y_ctr)
    dphi = phi2 - phi1
    dlam = np.deg2rad(x_ctr - lng)
    h = np.sin(dphi / 2.0) ** 2 + np.cos(phi1) * np.cos(phi2) * np.sin(dlam / 2.0) ** 2
    dist_km = 2.0 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(h))
    return y_ctr, x_ctr, dist_km


def _nearest_cell(mask: np.ndarray, affine, lat: float, lng: float) -> tuple[float, float, float] | None:
    """
    Find the True cell in *mask* nearest to (lat, lng) by geodesic distance.

    Returns ``(lat, lng, dist_km)``, the center of that cell and its haversine
    distance from the point, or None if *mask* has no True cells. Cell centers
    are ``affine * (col + 0.5, row + 0.5)``.
    """
    rows, cols = np.nonzero(mask)
    if rows.size == 0:
        return None

    y_ctr, x_ctr, dist_km = _cell_centers_and_distances(rows, cols, affine, lat, lng)
    i = int(np.argmin(dist_km))
    return float(y_ctr[i]), float(x_ctr[i]), float(dist_km[i])


def _largest_drainage_cell(acc: np.ndarray, affine, lat: float, lng: float,
                           max_dist_km: float) -> tuple[float, float, float, float] | None:
    """
    Find the cell with the largest flow accumulation within *max_dist_km* of
    (lat, lng), by geodesic distance. Of several cells with that value, the
    nearest wins.

    Returns ``(lat, lng, dist_km, accumulation)`` for that cell's center, or
    None if no cell within *max_dist_km* has data (accumulation > 0).
    """
    rows, cols = np.nonzero(np.asarray(acc) > 0)
    if rows.size == 0:
        return None

    y_ctr, x_ctr, dist_km = _cell_centers_and_distances(rows, cols, affine, lat, lng)
    near = dist_km <= max_dist_km
    if not near.any():
        return None

    values = np.where(near, np.asarray(acc)[rows, cols].astype(np.float64), -1.0)
    best = np.flatnonzero(values == values.max())
    i = int(best[np.argmin(dist_km[best])])
    return float(y_ctr[i]), float(x_ctr[i]), float(dist_km[i]), float(values[i])


def _snap_to_stream(streams: np.ndarray, affine, lat: float, lng: float,
                    max_dist_km: float) -> tuple[float | None, float | None, float | None]:
    """
    Snap a pour point to the nearest stream cell by *geodesic* distance,
    subject to a maximum snap distance in kilometers.

    This replaces pysheds' `snap_to_mask()`, which finds the nearest cell in
    raw coordinate (degree) space. Degree-space distance is anisotropic: away
    from the equator, one degree of longitude is much shorter than one degree
    of latitude, so degree-nearest snapping is biased toward north-south
    neighbors by up to a factor of 1/cos(latitude). This function measures
    true (haversine) distances instead, and also returns the snap distance,
    which newer versions of pysheds no longer provide.

    Parameters
    ----------
    streams : array-like of bool
        Boolean raster; True where flow accumulation exceeds the stream threshold.
    affine : affine.Affine
        The affine transform of the streams raster.
    lat, lng : float
        Coordinates of the pour point provided by the user.
    max_dist_km : float
        Maximum allowed snap distance in kilometers. If the nearest stream
        cell is farther than this, the snap fails.

    Returns
    -------
    (lat_snap, lng_snap, dist_km), or (None, None, None) if there are no
    stream cells or the nearest one is beyond max_dist_km.

    Coordinate convention: the returned coordinates are the *center* of the
    snapped cell, i.e. affine * (col + 0.5, row + 0.5). Distances are also
    measured to cell centers. Callers passing the result to pysheds'
    grid.catchment() should use snap='center', which resolves a cell-center
    coordinate to its cell unambiguously.
    """
    # Unit catchments are small, so this measures at most a few thousand cells.
    nearest = _nearest_cell(streams, affine, lat, lng)
    if nearest is None:
        logger.warning("No stream cells above the accumulation threshold in the unit catchment.")
        return None, None, None

    lat_snap, lng_snap, d = nearest
    if d > max_dist_km:
        logger.warning(
            f"Nearest stream cell is {d:.2f} km from the pour point, "
            f"beyond the maximum snap distance of {max_dist_km:.2f} km."
        )
        return None, None, None

    return lat_snap, lng_snap, d

# Suppress a harmless warning from rasterio:
# "DeprecationWarning: 'Memory' driver is deprecated since GDAL 3.11. Use 'MEM' onwards. Further messages of this type will be suppressed."
logging.getLogger("rasterio._env").setLevel(logging.ERROR)


def _outlet_cell(grid: Grid, shape: tuple[int, int], lat: float, lng: float) -> tuple[int, int] | None:
    """
    The (row, col) of the window cell that contains the outlet, or None if
    the outlet is outside the window. pysheds' nearest_cell doesn't check
    this: it returns indices past the edge, or negative ones.
    """
    col, row = grid.nearest_cell(lng, lat, snap='center')
    nrows, ncols = shape
    if not (0 <= row < nrows and 0 <= col < ncols):
        return None
    return row, col


# An outlet on the reach of a unit catchment that others drain into receives
# the flow of at least one of them, and each drains at least
# MERIT_REACH_THRESHOLD_KM2 at its outlet. An outlet off the reach receives
# none. _is_on_mainstem() draws the line halfway, which leaves a wide margin
# for cells where the rasterized catchment polygon and the flow directions
# disagree.
_MIN_INFLOW_KM2 = MERIT_REACH_THRESHOLD_KM2 / 2


def _is_on_mainstem(outlet_accum: float, split_cells: int, cell_area_km2: float,
                    has_inflow: bool) -> bool:
    """
    Decide whether the outlet is on its unit catchment's river reach, and so
    receives the flow from every upstream unit catchment.

    MERIT-Basins draws a river reach wherever the drainage area reaches
    MERIT_REACH_THRESHOLD_KM2 (25 km²), and gives each reach its own unit
    catchment, which begins at the confluence at the reach's upstream end.
    The unit catchments upstream therefore drain into the home catchment at
    one point on its reach, and their flow reaches the outlet only if the
    outlet is on the reach.

    Where unit catchments drain into the home catchment, the test is whether
    their flow reaches the outlet, not how much area it drains. The
    accumulation raster counts every cell that drains to the outlet, wherever
    it is, and the split counts those inside the home catchment. An outlet off
    the reach drains only cells inside the home catchment, so the two counts
    agree. An outlet on the reach also drains the unit catchments upstream, at
    least 25 km² more. Comparing drainage areas with the 25 km² threshold
    instead, as delineator 3.0.0 did, puts an off-reach stream draining just
    under 25 km² on the wrong side of it whenever the drainage area is a
    fraction of a percent off, and then attaches the upstream catchments
    across dry land.

    A headwater unit catchment has nothing upstream, so the counts always
    agree. There the outlet is on the reach if it drains at least the reach
    threshold. That doesn't change the watershed, which is the split either
    way, but it tells callers of building_blocks.split_catchment whether the
    outlet is on the reach.

    Note: I chose to use a single set of accumulation rasters for delineator,
    the version with the number of upstream pixels. The upstream *area* rasters
    are much larger files. So we use the function `pixel_area()` to find the
    local area of each cell, which should not change too much over the relatively
    small area of a unit catchment.

    Parameters
    ----------
    outlet_accum : float
        Flow accumulation (upstream pixel count) of the outlet cell, from the
        accumulation raster, which counts the cell itself.
    split_cells : int
        Number of cells in the split: the cells of the home unit catchment
        that drain to the outlet, the outlet included.
    cell_area_km2 : float
        Area of a cell at the outlet, in km².
    has_inflow : bool
        True if any unit catchment drains into the home catchment.
    """
    if has_inflow:
        return bool((outlet_accum - split_cells) * cell_area_km2 >= _MIN_INFLOW_KM2)
    return bool(outlet_accum * cell_area_km2 >= MERIT_REACH_THRESHOLD_KM2)


def _drainage_inside(fdir: np.ndarray, acc: np.ndarray) -> np.ndarray:
    """
    Flow accumulation counting only the cells inside the unit catchment: for
    each cell, how many of them drain to it, itself included.

    The accumulation raster counts every cell upstream, wherever it is. In a
    unit catchment that nothing drains into, the two are the same, except
    where its polygon overlaps a neighbor's. Some coastal unit catchments
    overlap the mouth of the river next to them by a cell or two: the raster
    gives those cells the whole river's drainage, nearly all of it outside
    the polygon, so a split there is only a cell or two.

    The flow that enters from outside is what a cell drains beyond itself and
    its upstream neighbors inside the catchment. It is subtracted from that
    cell and from every cell downstream.

    Parameters
    ----------
    fdir, acc : array-like
        Flow directions and accumulation (upstream pixel count), both 0
        outside the unit catchment.
    """
    # A border of zeros, so every cell has eight neighbors
    fdir = np.pad(np.asarray(fdir).astype(np.int64), 1)
    acc = np.pad(np.asarray(acc).astype(np.int64), 1)

    from_neighbors = np.zeros_like(acc)
    for code, (row_step, col_step) in _D8_STEPS.items():
        rows, cols = np.nonzero(fdir == code)
        from_neighbors[rows + row_step, cols + col_step] += acc[rows, cols]
    entering = np.where(acc > 0, acc - 1 - from_neighbors, 0)

    drainage = acc.copy()
    for row, col in np.argwhere(entering > 0):
        inflow = entering[row, col]
        # Each cell on the path drains the inflow and at least itself. A cell
        # outside the catchment drains 0, which ends the path.
        while drainage[row, col] > inflow:
            drainage[row, col] -= inflow
            step = _D8_STEPS.get(int(fdir[row, col]))
            if step is None:
                break
            row, col = row + step[0], col + step[1]
    return drainage[1:-1, 1:-1]


def _split_catchment(basin: int, lat: float, lng: float, catchment_poly: Polygon | MultiPolygon,
                     config: DelineatorConfig, no_reach: bool = False, has_inflow: bool = True) -> \
        tuple[Polygon | MultiPolygon | None, float | None, float | None, bool | None]:
    """
    Performs the detailed pixel-scale raster-based delineation for a watershed.

    To efficiently delineate large watersheds, we only use raster-based methods in a small area,
    the size of a single unit catchment that is most downstream. This results in big
    savings in processing time and memory use, making it possible to delineate even large watersheds
    on a laptop computer.

    Parameters
    ----------
    basin : int
        2-digit Pfafstetter code for the level 2 basin we're in (tells us which raster files to open)
    lat : float
        latitude
    lng : float
        longitude
    catchment_poly : Shapely Polygon or MultiPolygon
        a Shapely polygon; we'll use it to clip the flow accumulation raster to get an accurate snap
    config : DelineatorConfig
        a DelineatorConfig dataclass object
    no_reach : bool
        True if the unit catchment has no river reach and nothing drains into
        it: a coastal unit catchment (see queries._is_coastal_catchment), or a
        sink catchment that no reach flows into (queries._is_sink_catchment).
        No stream in such a catchment drains the default stream threshold, so
        if snapping finds no stream cell within ``config.search_dist``, the
        outlet snaps instead to the cell that drains the most within that
        distance. Only drainage from inside the catchment counts; see
        _drainage_inside.
    has_inflow : bool
        True if any unit catchment drains into this one. It decides how
        ``on_mainstem`` is found; see _is_on_mainstem.

    Returns
    -------
    poly : shapely Polygon or MultiPolygon
        the part of the terminal unit catchment that is upstream of the outlet point
    lat_snap : float
        latitude of the outlet, snapped to the river centerline in the accumulation raster
    lng_snap : float
        longitude of the outlet, snapped to the river centerline in the accumulation raster
    on_mainstem : bool
        True if the outlet is on the home catchment's river reach, so every
        upstream unit catchment drains to it; see _is_on_mainstem. None if
        the raster delineation failed.

    Raises
    ------
    _NoRasterData
        If the rasters don't cover the outlet, or the unit catchment continues
        past their edge and part of what drains to the outlet may be there.
    """

    # Get a bounding box for the unit catchment
    bounds = catchment_poly.bounds

    # Locate the flow direction raster (we will open it *using windowed
    # reading mode*, but first we need its transform to align the window).
    fdir_file = f"flowdir{basin}.tif"
    fdir_path = _find_data_file(fdir_file, config)
    if fdir_path is None:
        logger.warning(f"Could not load flow direction raster: {fdir_file}")
        return None, None, None, None
    logger.info(f"Loading flow direction raster from: {fdir_path}")

    if not os.path.isfile(fdir_path):
        logger.warning(f"Could not find flow direction raster: {fdir_path}")
        return None, None, None, None

    # Align the bounding box to the source raster's own pixel grid.
    #
    # pysheds uses the window bbox coordinates VERBATIM as the affine origin
    # of the windowed grid, pulling source pixels by nearest-index rounding.
    # If the bbox does not fall exactly on the source raster's pixel edges,
    # the windowed grid is georeferenced up to half a pixel away from where
    # the data truly sits, and everything downstream (snapping, delineation,
    # polygonization) comes out misregistered by that amount.
    #
    # Crucially, we make NO assumption about the raster's registration
    # (pixel edges vs. pixel centers on round-number coordinates). We read
    # the raster's affine transform and round the bounds outward to whole
    # pixel indices of THAT grid, padded by one pixel so that boundary-pixel
    # inclusion is robust to floating-point jitter when a polygon bound
    # lands exactly on a grid line.
    with rasterio.open(fdir_path) as src:
        T = src.transform
        src_height, src_width = src.height, src.width

    # Does the unit catchment continue past an edge of the rasters? Half a
    # pixel allows for rounding in the polygon's coordinates.
    west, east = T.c, T.c + src_width * T.a
    north, south = T.f, T.f + src_height * T.e
    cut_west, cut_east = bounds[0] < west - T.a / 2, bounds[2] > east + T.a / 2
    cut_north, cut_south = bounds[3] > north - T.e / 2, bounds[1] < south + T.e / 2
    is_cut = cut_west or cut_east or cut_north or cut_south
    beyond_edge = _NoRasterData(f"The rasters for megabasin {basin} end inside the outlet's unit catchment.")
    if is_cut and not (west < lng < east and south < lat < north):
        raise _NoRasterData(f"The rasters for megabasin {basin} don't cover the outlet.")

    # Fractional pixel indices of the polygon bounds. T.e is negative for
    # north-up rasters, so ymax (north) maps to the smallest row index.
    col_min = int(floor((bounds[0] - T.c) / T.a)) - 1
    col_max = int(ceil((bounds[2] - T.c) / T.a)) + 1
    row_min = int(floor((bounds[3] - T.f) / T.e)) - 1
    row_max = int(ceil((bounds[1] - T.f) / T.e)) + 1

    # Clamp to the raster extent
    col_min = max(col_min, 0)
    row_min = max(row_min, 0)
    col_max = min(col_max, src_width)
    row_max = min(row_max, src_height)

    # Convert back to coordinates: these lie exactly on the source pixel grid
    xmin_aligned = T.c + col_min * T.a
    xmax_aligned = T.c + col_max * T.a
    ymax_aligned = T.f + row_min * T.e
    ymin_aligned = T.f + row_max * T.e

    # Bounding box is xmin, ymin, xmax, ymax; it needs to be a tuple for pysheds.
    bounding_box = (xmin_aligned, ymin_aligned, xmax_aligned, ymax_aligned)

    # Get the Grid object that matches the flow direction grid, which we
    # can use to rasterize the unit catchment polygon
    grid = Grid.from_raster(str(fdir_path), window=bounding_box, nodata=0)

    # Now "clip" the rectangular flow direction grid even further so that it ONLY contains data
    # inside the boundaries of the terminal unit catchment.
    hexpoly = catchment_poly.wkb_hex
    poly = wkb.loads(hexpoly, hex=True)

    # It needs to be of type MultiPolygon to work with rasterio apparently
    if isinstance(poly, Polygon):
        poly = MultiPolygon([poly])

    polygon_list = list(poly.geoms)

    # Convert the polygon into a pixelized raster "mask".
    mymask = grid.rasterize(polygon_list)

    # LOAD Flow Direction Grid, and confine it to the home catchment.
    fdir = grid.read_raster(fdir_path, window=bounding_box, nodata=0)
    fdir[mymask == 0] = 0

    # Open the accumulation raster, again using windowed reading mode. It is
    # needed for snapping and for the mainstem test below.
    accum_file = f"accum{basin}.tif"
    accum_path = _find_data_file(accum_file, config)
    if accum_path is None or not os.path.isfile(accum_path):
        logger.warning(f"Could not load accumulation raster: {accum_file}")
        return None, None, None, None

    # pysheds grids expects a string, not a Path object
    acc = grid.read_raster(
        str(accum_path), window=bounding_box, window_crs=grid.crs, nodata=0
    )

    # MASK the accumulation raster to the unit catchment POLYGON.
    # I found that this step is essential for good pour point snapping
    acc[mymask == 0] = 0

    # Each cell counts itself, so where there is data, it is at least 1
    if not acc.any():
        raise _NoRasterData(f"The rasters for megabasin {basin} are blank in the outlet's unit catchment.")

    # Pour point snapping
    def snap_outlet() -> tuple[float | None, float | None]:
        """Snap the user-provided lat/lng coordinates to a valid point on the grid."""
        logger.info("Snapping pour point")

        # Snap the outlet to the nearest stream: a cell whose upstream
        # drainage area exceeds the user's stream threshold. The threshold is
        # used as given. MERIT-Basins reaches drain at least
        # MERIT_REACH_THRESHOLD_KM2, so at or below that value the home
        # catchment's reach provides snap targets. Above it, a small headwater
        # catchment may have none, and snapping fails with a warning.
        threshold_km2 = config.stream_threshold_km2

        # The accumulation raster counts upstream PIXELS, and the physical
        # area of a pixel depends on latitude (a 3-arcsecond pixel is about
        # 8,600 m2 at the equator but only 4,300 m2 at 60 degrees). Convert
        # the drainage-area threshold from km2 to a pixel count using the
        # pixel area at the pour point's latitude. The pixel dimensions are
        # read from the raster's own transform rather than assumed.
        cell_area_km2 = float(pixel_area(lat, abs(acc.affine.e), abs(acc.affine.a)))
        numpixels = threshold_km2 / cell_area_km2

        logger.info(
            f"Using stream threshold of {threshold_km2:.4g} km2 "
        )

        max_dist_km = config.search_dist

        if no_reach:
            # A coastal catchment drains to the sea, and a sink catchment with
            # no reach flowing in drains to its sink, along streams smaller
            # than the MERIT-Basins reach threshold, so at the default
            # threshold it has no stream cells at all. If none is within
            # reach, snap to the cell that drains the most instead.
            #
            # Leave out what drains in from outside: a cell that the polygon
            # shares with the river next to it is on that river, not on a
            # stream of this catchment.
            drainage = _drainage_inside(fdir, acc)
            nearest = _nearest_cell(drainage > numpixels, acc.affine, lat, lng)
            if nearest is not None and nearest[2] <= max_dist_km:
                logger.info(f"Snapped pour point moved {nearest[2]:.3f} km.")
                return nearest[0], nearest[1]
            largest = _largest_drainage_cell(drainage, acc.affine, lat, lng, max_dist_km)
            if largest is None:
                logger.warning(f"No cells with flow data within {max_dist_km:.4g} km of the outlet "
                               f"in its unit catchment, which has no river reach.")
                return None, None
            lat_snap, lng_snap, snap_dist_km, upstream_px = largest
            logger.warning(
                f"The outlet is in a coastal unit catchment or a small closed basin, where no stream drains "
                f"stream_threshold_km2 = {threshold_km2:.4g} km2 within {max_dist_km:.4g} km. "
                f"Snapped instead to the cell with the largest drainage area within that distance: "
                f"{upstream_px * cell_area_km2:.3g} km2, {snap_dist_km:.3f} km away."
            )
            return lat_snap, lng_snap

        # Snap the pour point to a point on the accumulation grid where accum (# of upstream pixels)
        # is greater than our threshold. This is conventionally called the streams layer.
        streams = acc > numpixels
        if not streams.any():
            max_area_km2 = float(acc.max()) * cell_area_km2
            logger.warning(
                f"No stream cells in the unit catchment: its largest drainage area is "
                f"{max_area_km2:.4g} km2, below stream_threshold_km2 = {threshold_km2:.4g}. "
                f"Lower stream_threshold_km2 to delineate this outlet."
            )
            return None, None

        # Snap to the nearest stream cell by true (geodesic) distance, limited
        # to a maximum snap distance in km. See _snap_to_stream for details.
        try:
            lat_snap, lng_snap, snap_dist_km = _snap_to_stream(
                streams, acc.affine, lat, lng, max_dist_km
            )
            if lat_snap is None:
                return None, None
            logger.info(f"Snapped pour point moved {snap_dist_km:.3f} km.")
            return lat_snap, lng_snap

        except Exception as e:
            logger.warning(f"Could not snap the pour point. Error: {e}")
            return None, None

    # Snap the pour point.
    # Both paths use the cell-center coordinate convention: _snap_to_stream
    # returns cell centers, and raw user coordinates resolved with
    # snap='center' is consistent with TauDEM's behavior.
    if config.snapping:
        lat_snap, lng_snap = snap_outlet()
        if is_cut:
            # Is a stream past the edge nearer than the one found?
            km_per_deg_lng = KM_PER_DEGREE * math.cos(math.radians(lat))
            km_to_edge = min(km for km, cut in (
                ((lng - west) * km_per_deg_lng, cut_west), ((east - lng) * km_per_deg_lng, cut_east),
                ((north - lat) * KM_PER_DEGREE, cut_north), ((lat - south) * KM_PER_DEGREE, cut_south)) if cut)
            if lat_snap is None or no_reach:
                searched_km = config.search_dist
            else:
                searched_km = math.hypot((lng_snap - lng) * km_per_deg_lng, (lat_snap - lat) * KM_PER_DEGREE)
            if searched_km > km_to_edge:
                raise beyond_edge
        if lat_snap is None:
            return None, None, None, None
    else:
        lat_snap, lng_snap = lat, lng
        # search_dist may have matched a unit catchment that doesn't contain
        # the outlet, which is offshore or in a gap between catchments. Outside
        # the catchment the flow directions were masked to 0, so pysheds would
        # return the outlet's own cell: a one-pixel watershed of 0 km².
        # Snapping moves the outlet into the catchment; without it, there is
        # no watershed at the point as given.
        cell = _outlet_cell(grid, mymask.shape, lat, lng)
        if cell is None or not mymask[cell]:
            logger.warning(
                f"The outlet {lat:.5f}, {lng:.5f} is outside every unit catchment. It was matched "
                f"to the nearest one within search_dist = {config.search_dist:.4g} km, but "
                f"with snapping=False the outlet is used as given, and there is no "
                f"watershed there. Move the outlet onto land, or set snapping=True."
            )
            return None, None, None, None

    # The outlet cell's flow accumulation, for the mainstem test below. Read it
    # now: clipping the grid to the split moves its origin. A snapped outlet
    # is always inside the window, as is one given with snapping off (checked
    # above).
    cell = _outlet_cell(grid, acc.shape, lat_snap, lng_snap)
    outlet_accum = 0.0 if cell is None else float(acc[cell])
    cell_area_km2 = float(pixel_area(lat_snap, abs(acc.affine.e), abs(acc.affine.a)))

    # Finally, here is the raster based watershed delineation with pysheds!
    logger.info("Splitting home unit catchment")
    try:
        catch = grid.catchment(fdir=fdir, x=lng_snap, y=lat_snap, dirmap=DIRMAP,
                               xytype='coordinate', recursionlimit=15000, snap='center')
        split_cells = int(np.count_nonzero(catch))
        # Whatever flows in from past an edge of the rasters crosses the cells
        # along it. pysheds always leaves the outermost cells of its grid out
        # of a catchment, so look at the ones beside them too.
        inflow_unknown = ((cut_west and catch[:, :2].any()) or (cut_east and catch[:, -2:].any())
                          or (cut_north and catch[:2, :].any()) or (cut_south and catch[-2:, :].any()))
        # Clip the bounding box to the catchment
        grid.clip_to(catch)
        clipped_catch = grid.view(catch, dtype=np.uint8)
    except Exception as e:
        logger.error(f"ERROR: something went wrong during pysheds grid.catchment(). Error: {e}")
        return None, lat_snap, lng_snap, None

    if inflow_unknown:
        raise beyond_edge

    # Does the flow from the upstream unit catchments reach this outlet? A
    # unit catchment with no river reach has none to be on.
    on_mainstem = (not no_reach) and _is_on_mainstem(outlet_accum, split_cells, cell_area_km2, has_inflow)
    logger.info(f"The outlet drains {outlet_accum:.0f} cells, {split_cells} of them in its unit "
                f"catchment; on the river reach: {on_mainstem}")

    # Convert high-precision raster subcatchment to a polygon using pysheds method .polygonize()
    logger.info("Convert split catchment raster to polygon")
    shapes = grid.polygonize(clipped_catch)

    polygons = [shape(geom) for geom, value in shapes]
    multi = MultiPolygon(polygons)

    # No coordinate adjustment needed: the window grid is aligned to the
    # source raster, snapped coordinates are true cell centers, and the
    # polygonized boundary vertices fall on true pixel edges.
    return multi, lat_snap, lng_snap, on_mainstem


def _drainage_between(basin: int, upper: tuple[float, float], lower: tuple[float, float],
                      config: DelineatorConfig) -> float:
    """
    The drainage area a stream gains between two cells on it, in km².

    The accumulation raster counts upstream pixels, and a pixel's area depends
    on its latitude. For a whole river basin, which can span 20 degrees or
    more, the count times the pixel area at one cell is badly off: 37% too
    small near the mouth of the Yenisei, 16% too large at the Mississippi's.
    The pixels that join between two cells of one unit catchment are all
    nearby, so for them it is accurate.

    Parameters
    ----------
    basin : int
        Megabasin ID, which selects the accumulation raster.
    upper, lower : tuple of (lng, lat)
        Points in the two cells, the upstream one first.
    config : DelineatorConfig
        Used to locate the raster.
    """
    accum_path = _find_data_file(f"accum{basin}.tif", config)
    if accum_path is None:
        raise FileNotFoundError(f"accum{basin}.tif")
    with rasterio.open(accum_path) as src:
        counts = [float(value[0]) for value in src.sample([upper, lower])]
        pixel_h, pixel_w = abs(src.transform.e), abs(src.transform.a)
    mid_lat = (upper[1] + lower[1]) / 2
    return (counts[1] - counts[0]) * float(pixel_area(mid_lat, pixel_h, pixel_w))


class _RasterWindow:
    """The flow direction and accumulation rasters, read over one window."""

    def __init__(self, fdir_src, acc_src, row: int, col: int, margin: int):
        self.row0 = max(row - margin, 0)
        self.col0 = max(col - margin, 0)
        row1 = min(row + margin + 1, fdir_src.height)
        col1 = min(col + margin + 1, fdir_src.width)
        window = Window(self.col0, self.row0, col1 - self.col0, row1 - self.row0)
        self.transform = fdir_src.window_transform(window)
        self.fdir = fdir_src.read(1, window=window)
        self.acc = acc_src.read(1, window=window)

    def contains(self, row: int, col: int) -> bool:
        """True if source cell (row, col) is inside this window."""
        nrows, ncols = self.fdir.shape
        return 0 <= row - self.row0 < nrows and 0 <= col - self.col0 < ncols


def _trace_flow_path(basin: int, lat: float, lng: float, config: DelineatorConfig,
                     catchment_reach: Callable[[float, float], LineString | MultiLineString | None]) -> \
        tuple[list[tuple[float, float]], float, bool] | None:
    """
    Follow the flow direction raster downstream from a point, one cell at a
    time, until the path reaches a river reach, a river mouth, or an inland sink.

    The walk stops at the first cell on the river reach of the unit catchment
    the cell is in, and the river network carries the path on from there (see
    core.trace_downstream). MERIT-Basins draws its reaches through the centers
    of the raster cells they cross, one vertex per cell, so a cell is on the
    reach if the reach passes through its center, and the two paths meet
    exactly.

    Delineator 3.0.0 stopped instead at the first cell that drains
    MERIT_REACH_THRESHOLD_KM2 (25 km²), where MERIT-Basins starts a reach.
    Near the equator, where its pixel areas were 0.67% too large, that could
    be a cell on a stream draining 24.9 km², which no reach follows, and the
    path then jumped across land to the nearest point on the reach.

    The rasters are read in windows around the current cell, so a long path
    costs a few small reads, never the whole raster.

    Parameters
    ----------
    basin : int
        Megabasin ID, which selects the raster files.
    lat, lng : float
        The starting point, in decimal degrees.
    config : DelineatorConfig
        Used to locate the rasters, and for ``search_dist``.
    catchment_reach : core._CatchmentReaches
        ``catchment_reach(x, y)`` returns the river reach of the unit
        catchment that contains the point (x, y), or None if that catchment
        has no reach (a coastal or sink catchment) or no catchment contains
        the point. It is called with the center of every cell on the path.
        ``catchment_reach.comid`` is then the catchment, or None.

    Returns
    -------
    coords : list of (lng, lat)
        The path: the point itself, then the center of each cell the flow
        passes through. If the point's own cell is on a river reach, the path
        is just that cell's center. If the point is on a no-data cell (for
        example, just offshore), the path starts instead at the center of the
        nearest land cell within ``config.search_dist`` km.
    uparea_km2 : float
        Drainage area of the last cell, in km²: its upstream pixel count
        times the area of a pixel at its latitude. Right for the small streams
        the path follows, but not where it ends on a large river or in the
        sink of one, whose basin spans many latitudes. trace_downstream takes
        the drainage area there from the river database instead.
    on_reach : bool
        True if the path ended on a river reach. False if it ended first at a
        river mouth, an inland sink, or the edge of the data.

    Returns None if a raster is unavailable, if no land cell is within
    ``config.search_dist`` km of the point, or if the flow directions loop.

    Raises
    ------
    _NoRasterData
        If the rasters don't cover the point, or the flow leaves them where
        the land goes on.
    """
    fdir_path = _find_data_file(f"flowdir{basin}.tif", config)
    accum_path = _find_data_file(f"accum{basin}.tif", config)
    if fdir_path is None or accum_path is None:
        logger.warning(f"Could not load the flow direction and accumulation rasters for megabasin {basin}.")
        return None

    with rasterio.open(fdir_path) as fdir_src, rasterio.open(accum_path) as acc_src:
        T = fdir_src.transform
        n_rows, n_cols = fdir_src.height, fdir_src.width
        pixel_h, pixel_w = abs(T.e), abs(T.a)
        # A reach through a cell passes through its center. It passes at
        # least 0.7 pixels from the centers of the cells beside it, the
        # distance from a diagonal step to the centers of the other two cells
        # of its 2 x 2 block. A quarter pixel tells the two apart, and
        # allows for rounding in the stored vertices.
        on_reach_deg = min(pixel_h, pixel_w) / 4

        def cell_of(y: float, x: float) -> tuple[int, int]:
            return int(floor((y - T.f) / T.e)), int(floor((x - T.c) / T.a))

        row, col = cell_of(lat, lng)
        if not (0 <= row < n_rows and 0 <= col < n_cols):
            raise _NoRasterData(f"The rasters for megabasin {basin} don't cover the point.")

        # The first window must reach search_dist km from the point, in case
        # the point is offshore and we look for the nearest land cell.
        dx, dy = _search_box_degrees(Point(lng, lat), config.search_dist)
        margin = max(_WALK_MARGIN_PX, int(ceil(max(dx / pixel_w, dy / pixel_h))) + 1)
        win = _RasterWindow(fdir_src, acc_src, row, col, margin)

        coords = [(lng, lat)]
        if win.fdir[row - win.row0, col - win.col0] == FDIR_NODATA:
            nearest = _nearest_cell(win.fdir != FDIR_NODATA, win.transform, lat, lng)
            if nearest is None or nearest[2] > config.search_dist:
                logger.warning(
                    f"No land in the flow direction raster within search_dist = "
                    f"{config.search_dist} km of the point {lat}, {lng}."
                )
                return None
            lat_land, lng_land, dist_km = nearest
            logger.info(f"The point is off the land; starting the flow path at the "
                        f"nearest land cell, {dist_km:.3f} km away.")
            row, col = cell_of(lat_land, lng_land)
            coords = []

        visited = set()
        uparea_km2 = 0.0
        while True:
            if not win.contains(row, col):
                win = _RasterWindow(fdir_src, acc_src, row, col, _WALK_MARGIN_PX)
            r, c = row - win.row0, col - win.col0
            fdir = int(win.fdir[r, c])

            # The flow left the land without a river mouth code; end on the last land cell
            if fdir == FDIR_NODATA:
                return coords, uparea_km2, False

            if (row, col) in visited:
                logger.warning(f"The flow directions loop at row {row}, column {col} of flowdir{basin}.tif.")
                return None
            visited.add((row, col))

            if len(visited) == 1 and win.acc[r, c] == 0:
                # Each cell counts itself, so where there is data, it is at least 1
                raise _NoRasterData(f"The rasters for megabasin {basin} are blank at the point.")

            x = T.c + (col + 0.5) * T.a
            y = T.f + (row + 0.5) * T.e
            coords.append((x, y))

            # The accumulation raster counts upstream pixels
            uparea_km2 = float(win.acc[r, c]) * float(pixel_area(y, pixel_h, pixel_w))
            reach = catchment_reach(x, y)
            if reach is not None and shapely.dwithin(reach, Point(x, y), on_reach_deg):
                # The point's own cell is on the reach: start at the cell
                # center, on the reach, rather than with a stub from the point
                if len(visited) == 1:
                    coords = coords[-1:]
                return coords, uparea_km2, True

            step = _D8_STEPS.get(fdir)
            if step is None:
                # A river mouth or an inland sink: the flow ends here
                return coords, uparea_km2, False

            row, col = row + step[0], col + step[1]
            if not (0 <= row < n_rows and 0 <= col < n_cols):
                catchment_reach(T.c + (col + 0.5) * T.a, T.f + (row + 0.5) * T.e)
                if catchment_reach.comid is not None:
                    raise _NoRasterData(f"The flow path leaves the rasters for megabasin {basin} on land.")
                return coords, uparea_km2, False
