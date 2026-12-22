import math
import logging
from pathlib import Path

import numpy as np
from pyproj import Transformer, CRS
import shapely
from shapely import STRtree
from shapely.affinity import translate
from shapely.geometry import MultiLineString, MultiPoint, MultiPolygon, Polygon, box
from shapely.geometry.base import BaseGeometry
import geopandas as gpd

from delineator.constants import KM_PER_DEGREE, PARQUET_OUTPUT_FORMATS, ROUNDING_DECIMALS
from delineator.settings import DelineatorConfig, _require_pyarrow
from delineator.validation import _BAD_ID_CHARS, _BAD_ID_CHARS_TEXT

logger = logging.getLogger(__name__)

# The files of a shapefile: the first five are the ones GDAL writes, and the
# rest are indexes and metadata that GIS programs add
_SHAPEFILE_SUFFIXES = (".shp", ".shx", ".dbf", ".prj", ".cpg", ".qix", ".sbn", ".sbx", ".shp.xml")

# The WGS84 ellipsoid, for pixel_area(): equatorial radius in meters, and
# the square of its eccentricity
_WGS84_A = 6378137.0
_WGS84_E2 = 6.69437999014e-3


def _validate_outlet_coordinates(lat: float, lng: float) -> tuple[float, float]:
    """
    Validates the geographical coordinates (latitude and longitude) of an outlet
    ensuring they fall within acceptable ranges.

    Parameters
    ----------
    lat : float
        Latitude of the outlet in decimal degrees. Must be a finite float value
        between -60 and 85 (exclusive).
    lng : float
        Longitude of the outlet in decimal degrees. Must be a finite float
        value between -180 and 180 (exclusive).

    Returns
    -------
    tuple[float, float]
        Validated latitude and longitude.

    Raises
    ------
    TypeError
        If latitude or longitude cannot be converted to float
        (e.g. None or a non-numeric object).
    ValueError
        If latitude or longitude are unparseable strings, not finite,
        or fall outside the allowed range.
    """
    lat = float(lat)
    lng = float(lng)

    if not math.isfinite(lat):
        raise ValueError(f"Latitude must be finite. Got {lat}")

    if not math.isfinite(lng):
        raise ValueError(f"Longitude must be finite. Got {lng}")

    if lat <= -60:
        raise ValueError("Latitude must be greater than -60°")

    if lat >= 85:
        raise ValueError("Latitude must be less than 85°")

    if lng <= -180:
        raise ValueError("Longitude must be greater than -180°")

    if lng >= 180:
        raise ValueError("Longitude must be less than 180°")

    return lat, lng


def _ring_area_km2(ring) -> float:
    """
    Approximate area in km² of a shapely LinearRing (e.g. a polygon interior),
    using a local equirectangular conversion at the ring's own latitude:

        km² = deg² * KM_PER_DEGREE² * cos(latitude)

    Accurate to within about 1% (the residual is mostly the spherical-Earth
    approximation, not hole size); ample for threshold tests. For accurate
    areas of large geometries use _get_polygon_area instead.
    """
    p = Polygon(ring)
    lat = p.representative_point().y
    return p.area * KM_PER_DEGREE ** 2 * abs(math.cos(math.radians(lat)))


def _holes_to_fill(poly: Polygon, area_max_km2: float) -> set[int]:
    """The indexes of the interior rings of *poly* that _close_holes fills: every one if area_max_km2 is 0."""
    return {i for i, ring in enumerate(poly.interiors)
            if area_max_km2 == 0 or _ring_area_km2(ring) <= area_max_km2}


def _close_holes(poly: Polygon | MultiPolygon, area_max_km2: float) -> Polygon | MultiPolygon:
    """
    Fill the small interior holes ("donut holes") in a polygon.

    Parameters
    ----------
    poly : shapely Polygon or MultiPolygon
        The geometry, in unprojected lat/lng coordinates (EPSG:4326).
    area_max_km2 : float
        Keep holes that are larger than this, in square kilometers.
        Fill any holes less than or equal to this.
        Enter 0 to fill all holes.
        Each hole's area is converted to km² locally at the hole's own latitude.

    Returns
    -------
    shapely Polygon or MultiPolygon
        The geometry with small holes filled, of the same type as ``poly``.
        ``poly`` itself if it has none to fill. A part of a MultiPolygon that
        lies inside a filled hole of another part is dropped, since the
        filled part now covers it.

    Raises
    ------
    ValueError
        If ``poly`` is not a Polygon or MultiPolygon.
    """

    if isinstance(poly, Polygon):
        # Handle Polygon case
        to_fill = _holes_to_fill(poly, area_max_km2)
        if not to_fill:
            return poly
        kept = [ring for i, ring in enumerate(poly.interiors) if i not in to_fill]
        return Polygon(poly.exterior.coords, holes=kept)

    elif isinstance(poly, MultiPolygon):
        # Handle MultiPolygon case
        parts = list(poly.geoms)
        filled = [Polygon(part.interiors[i]) for part in parts for i in _holes_to_fill(part, area_max_km2)]
        if not filled:
            return poly

        # A hole can hold another part, as where a cell touches the rest only
        # at a corner. Kept, it would overlap the filled part, which is
        # invalid and counts its area twice.
        inside = STRtree([part.representative_point() for part in parts]).query(filled, predicate="contains")[1]
        covered = set(inside.tolist())
        return MultiPolygon([_close_holes(part, area_max_km2) for i, part in enumerate(parts)
                             if i not in covered])
    else:
        raise ValueError("Unsupported geometry type")


def _reproject(geom, transformer: Transformer):
    """
    Reproject a shapely geometry with a pyproj Transformer (built with always_xy=True).

    Replaces the deprecated shapely.ops.transform(transformer.transform, geom).
    shapely.transform hands over all coordinates as one (N, 2) array, so pyproj
    transforms them in a single vectorized call.
    """
    return shapely.transform(
        geom, lambda xy: np.column_stack(transformer.transform(xy[:, 0], xy[:, 1]))
    )


def _get_polygon_area(poly: Polygon | MultiPolygon) -> float:
    """
    Calculates the area of a Shapely Polygon (or MultiPolygon) in km²

    Assumes the input is in unprojected raw lat, lng coordinates (CRS 4326)
    and projects it first to a locally-centered azimuthal equal-area projection.
    Works accurately anywhere on Earth.

    Parameters
    ----------
    poly : shapely Polygon or MultiPolygon
        The geometry, in EPSG:4326.

    Returns
    -------
    float
        The area, in km².
    """

    # Use the polygon centroid to define a custom LAEA projection
    lon, lat = poly.centroid.x, poly.centroid.y

    crs_laea = CRS.from_proj4(
        f"+proj=laea +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m"
    )
    crs_wgs84 = CRS.from_epsg(4326)

    transformer = Transformer.from_crs(crs_wgs84, crs_laea, always_xy=True)

    projected_poly = _reproject(poly, transformer)

    # Get the area in m -> km²
    return projected_poly.area / 1e6


def _cut_at_180(geometry: BaseGeometry) -> BaseGeometry:
    """
    Cut a geometry that runs past longitude 180 or -180 there, and move the part beyond to the other side.

    A watershed that crosses the 180° meridian is one piece, with longitudes
    such as -182 (see spatial._from_data_longitudes). KML allows only -180 to
    180, and GDAL's KML driver changes -182 to 178 one vertex at a time, which
    stretches the shape around the globe.
    """
    min_lng, _, max_lng, _ = geometry.bounds
    if geometry.is_empty or (min_lng >= -180 and max_lng <= 180):
        return geometry
    dimension = shapely.get_dimensions(geometry)
    pieces = []
    for shift in (-360, 0, 360):
        inside = geometry.intersection(box(-180 - shift, -90, 180 - shift, 90))
        # Where the geometry only touches the meridian, leave out the line or point they share
        pieces += [translate(part, shift) for part in shapely.get_parts(shapely.get_parts(inside))
                   if not part.is_empty and shapely.get_dimensions(part) == dimension]
    if len(pieces) == 1:
        return pieces[0]
    return (MultiPoint, MultiLineString, MultiPolygon)[dimension](pieces)


def _delete_layer_file(path: Path) -> None:
    """Delete an output file that holds one layer, if it exists, with the other files of a shapefile."""
    if not path.exists():
        return
    # The .shp goes first: if another program has it open, nothing is deleted
    suffixes = _SHAPEFILE_SUFFIXES if path.suffix == ".shp" else (path.suffix,)
    for suffix in suffixes:
        path.with_suffix(suffix).unlink(missing_ok=True)
    logger.info(f"Deleted {path}, left from an earlier run")


def write_outputs(watershed_gdf: gpd.GeoDataFrame | None = None,
                  rivers_gdf: gpd.GeoDataFrame | None = None,
                  outlets_gdf: gpd.GeoDataFrame | None = None,
                  config: DelineatorConfig | None = None,
                  id: str | int | None = None,
                  flowpath_gdf: gpd.GeoDataFrame | None = None,
                  name: str | None = None,
                  overwrite: bool = True) -> list[Path]:
    """
    Write the watershed, rivers and outlets, or a flow path, to disk.

    Files go in ``config.output_dir`` in the format ``config.output_format``.
    GeoPackage (``gpkg``) writes a single file with one layer for each input:
    ``watershed.gpkg``, or ``flowpath.gpkg`` when there is a flow path and no
    watershed. Other formats write one file per layer: ``watershed``,
    ``rivers``, ``outlets`` and ``flowpath``. ``id`` and ``name`` change these
    names. An existing file of the same name is replaced, unless ``overwrite``
    is False. The outputs are replaced as a whole, not added to: a new
    GeoPackage has only the layers given here, and with one file per layer,
    replacing a watershed also deletes the ``rivers`` and ``outlets`` files
    that went with it if they aren't written again. Supported formats include:

    - shapefile: ``shp``
    - GeoPackage: ``gpkg``
    - GeoJSON: ``geojson``, ``json``
    - GeoParquet: ``parquet``, ``geoparquet`` (needs pyarrow:
      ``pip install "delineator[parquet]"``)
    - KML: ``kml``

    Parameters
    ----------
    watershed_gdf : GeoDataFrame, optional
        The watershed, as returned by ``delineate``. Skipped if None.
    rivers_gdf : GeoDataFrame, optional
        The rivers. Skipped if None.
    outlets_gdf : GeoDataFrame, optional
        The outlet points. Skipped if None.
    config : DelineatorConfig, optional
        Supplies ``output_dir``, ``output_format`` and ``round_coordinates``.
        If not provided, one is created with default settings.
    id : str or int, optional
        Appended to each file name, as in ``watershed_{id}.gpkg``, so that
        outputs for several outlets do not overwrite each other. It can't
        contain characters that Windows doesn't allow in a file name
        (``< > : " / \\ | ? *``), on any platform.
    flowpath_gdf : GeoDataFrame, optional
        The downstream flow path, as returned by ``trace_downstream``.
        Skipped if None.
    name : str, optional
        The file name to write, without its extension or folder, in place of
        the names above. ``name="kamo"`` writes ``kamo.gpkg``, with all the
        layers. Formats with one file per layer write the watershed (or the
        flow path, when there is no watershed) to ``kamo.geojson`` and each
        other layer beside it, as in ``kamo_rivers.geojson``. Can't be used
        with ``id``.
    overwrite : bool, optional
        If True (the default), files of the same name are replaced. If
        False, they are left as they are, and the outputs get the lowest
        free number instead: ``watershed_2.gpkg``, ``watershed_3.gpkg`` and
        so on. With one file per layer, all of a call's files get the same
        number.

    Returns
    -------
    list of Path
        The files written, in the order they were written. Empty if all the
        inputs are None.

    Raises
    ------
    ValueError
        If both ``name`` and ``id`` are given, if ``name`` is blank or has a
        folder in it, or if either has a character that can't be in a file
        name.

    Notes
    -----
    When ``config.round_coordinates`` is True, watershed, river and flow
    path coordinates are rounded to 6 decimal places before writing. The rounding is applied to copies, so the GeoDataFrames passed
    in are not modified. If all the inputs are None, nothing is written and a
    warning is logged.
    """
    if name is not None:
        if id is not None:
            raise ValueError("Give write_outputs a name or an id, not both: each names the output files.")
        if not name.strip() or Path(name).name != name:
            raise ValueError(f"name must be a file name with no folder, such as \"kamo\", not {name!r}. "
                             "Set config.output_dir for the folder.")

    # On Windows, a colon doesn't fail: "watershed_USGS:01.gpkg" writes to a
    # hidden stream of an empty file named watershed_USGS
    for label, value in (("id", id), ("name", name)):
        if value is not None and _BAD_ID_CHARS.search(str(value)):
            raise ValueError(f"{label} {str(value)!r} can't be used in a file name: it can't contain "
                             f"{_BAD_ID_CHARS_TEXT} or control characters.")

    if config is None:
        config = DelineatorConfig()

    output_dir = config.output_dir
    output_format = config.output_format.lower().lstrip(".")
    extension = "parquet" if output_format in PARQUET_OUTPUT_FORMATS else output_format

    drivers = {
        "shp": "ESRI Shapefile",
        "gpkg": "GPKG",
        "geojson": "GeoJSON",
        "json": "GeoJSON",
        "kml": "KML",
    }

    layers = {
        "outlets": outlets_gdf,
        "watershed": watershed_gdf,
        "rivers": rivers_gdf,
        "flowpath": flowpath_gdf,
    }
    layers = {layer_name: gdf for layer_name, gdf in layers.items() if gdf is not None}

    if not layers:
        logger.warning("Nothing to write: the watershed, rivers, outlets and flow path are all None.")
        return []

    # Name the files after what they hold: a flow path on its own, or a watershed.
    # With name= and one file per layer, this layer's file is the one with no suffix.
    main_layer = "flowpath" if watershed_gdf is None and flowpath_gdf is not None else "watershed"
    suffix = "" if id is None else f"_{id}"

    def layer_path(layer_name: str, tag: str = "") -> Path:
        """A layer's output file. All the layers of a GeoPackage share one."""
        if output_format == "gpkg":
            stem = f"{name}{tag}" if name is not None else f"{main_layer}{suffix}{tag}"
        elif name is not None:
            stem = f"{name}{tag}" if layer_name == main_layer else f"{name}{tag}_{layer_name}"
        else:
            stem = f"{layer_name}{suffix}{tag}"
        return output_dir / f"{stem}.{extension}"

    def paths_numbered(number: int | None) -> dict[str, Path]:
        """Each layer's output file, with the number (if any) that keeps it from replacing another."""
        tag = "" if number is None else f"_{number}"
        # The main layer first
        layer_names = sorted(layers, key=lambda layer_name: layer_name != main_layer)
        return {layer_name: layer_path(layer_name, tag) for layer_name in layer_names}

    number = None
    paths = paths_numbered(number)
    if not overwrite:
        while any(path.exists() for path in paths.values()):
            number = 2 if number is None else number + 1
            paths = paths_numbered(number)

    output_dir.mkdir(parents=True, exist_ok=True)

    # With one file per layer, the rivers and outlets of the watershed being
    # replaced would otherwise stay beside the new one, if it is written
    # without them (rivers=False, or a coastal outlet with no rivers). A
    # GeoPackage is replaced as a whole below. A flow path named by id has a
    # file of its own (flowpath_x), from another run, so it stays. They are
    # deleted last, so that nothing is lost if the new files can't be written.
    left_over = []
    if overwrite and output_format != "gpkg" and main_layer in layers and paths[main_layer].exists():
        beside = ["rivers", "outlets"] if main_layer == "watershed" or name is not None else []
        if name is not None:
            beside.append("flowpath")
        left_over = [layer_path(layer_name) for layer_name in beside if layer_name not in layers]

    # Round coordinates, if requested, on copies so the caller's data is untouched
    if config.round_coordinates:
        grid_size = 10 ** -ROUNDING_DECIMALS
        for layer_name in ("watershed", "rivers", "flowpath"):
            gdf = layers.get(layer_name)
            if gdf is not None:
                gdf = gdf.copy()
                gdf["geometry"] = shapely.set_precision(gdf.geometry, grid_size=grid_size)
                layers[layer_name] = gdf

    if output_format in PARQUET_OUTPUT_FORMATS:
        # DelineatorConfig checks this whenever output_format is set; this is a
        # cheap backstop, for a config copied or unpickled into a new environment
        _require_pyarrow()
        for layer_name, output_path in paths.items():
            layers[layer_name].to_parquet(output_path, index=False)
            logger.info(f"Wrote {output_path}")
        for path in left_over:
            _delete_layer_file(path)
        return list(paths.values())

    if output_format == "gpkg":
        output_path = next(iter(paths.values()))  # the same file for every layer

        # GDAL replaces an existing GeoPackage's layers one at a time, so any
        # layer not written here (rivers=False, or a coastal outlet with no
        # rivers) would survive from an earlier run. Start a new file instead.
        output_path.unlink(missing_ok=True)

        for layer_name, gdf in layers.items():
            gdf.to_file(
                output_path,
                layer=layer_name,
                driver="GPKG",
                encoding="utf-8",
                index=False,
            )
        logger.info(f"Wrote {output_path}")
        return [output_path]

    driver = drivers.get(output_format)

    if output_format == "kml":
        for layer_name, gdf in layers.items():
            layers[layer_name] = gdf.set_geometry([_cut_at_180(g) for g in gdf.geometry], crs=gdf.crs)

    # All other formats (SHP, GeoJSON, KML)
    for layer_name, output_path in paths.items():
        gdf = layers[layer_name]

        write_kwargs = {
            "filename": output_path,
            "encoding": "utf-8",
            "index": False,
        }

        if driver is not None:
            write_kwargs["driver"] = driver

        if output_format == "shp":
            write_kwargs["layer"] = layer_name

        gdf.to_file(**write_kwargs)
        logger.info(f"Wrote {output_path}")

    for path in left_over:
        _delete_layer_file(path)
    return list(paths.values())


def earth_radius(lat=None, unit='m'):
    """
    Return the radius of the Earth, optionally as a function of latitude.

    Python port from the Climate Data Toolbox for Matlab.

    Parameters
    ----------
    lat : float or array-like, optional
        Latitude(s) in decimal degrees at which to calculate the radius on the
        WGS84 ellipsoid. If None, returns the nominal radius of 6,371 km.
    unit : {'m', 'km'}, optional
        Unit of the output: 'm' for meters (default) or 'km' for kilometers.

    Returns
    -------
    float or ndarray
        The radius of the Earth, an array if ``lat`` is array-like.
    """
    # Nominal radius of the Earth in meters
    r = 6371000

    # If latitude is provided, calculate the radius as a function of latitude
    if lat is not None:
        a = 6378137  # equatorial radius in meters, WGS84
        b = 6356752  # polar radius in meters, WGS84
        lat = np.asarray(lat)
        lat_rad = np.deg2rad(lat)
        r = np.sqrt(((a ** 2 * np.cos(lat_rad)) ** 2 + (b ** 2 * np.sin(lat_rad)) ** 2) /
                    ((a * np.cos(lat_rad)) ** 2 + (b * np.sin(lat_rad)) ** 2))

    # Convert to kilometers if requested
    if unit.lower() == 'km':
        r = r / 1000

    return r


def pixel_area(latitude: float, lat_resolution: float, lon_resolution: float | None) -> float:
    """
    Calculate the area of a pixel on the Earth's surface in EPSG:4326.

    The pixel is measured on the WGS84 ellipsoid, as MERIT Hydro measures the
    cells it sums into its upstream drainage area (``upa``). Its height is the
    meridional radius of curvature times the pixel's latitude span, and its
    width the radius of its circle of latitude times its longitude span, both
    taken at the pixel's center. For pixels as small as MERIT's, this is the
    exact area to about one part in 10¹⁰.

    Up to delineator 3.0.0, this used the geocentric radius for both sides,
    which overstated a pixel's area by 0.67% at the equator and understated
    it by 0.8% at 60°. Near the equator, a stream draining 24.9 km² then
    appeared to drain more than MERIT-Basins' 25 km² reach threshold.

    Parameters
    ----------
    latitude : float
        Latitude of the pixel's center, in decimal degrees.
    lat_resolution : float
        Pixel height (latitude resolution), in degrees.
    lon_resolution : float or None
        Pixel width (longitude resolution), in degrees. If None, assumed equal
        to ``lat_resolution`` (square pixels, the most common case).

    Returns
    -------
    float
        The pixel area, in km².
    """

    # If no longitude resolution given, assume square pixels
    if lon_resolution is None:
        lon_resolution = lat_resolution

    phi = np.deg2rad(latitude)
    w = 1 - _WGS84_E2 * np.sin(phi) ** 2
    meridional_radius = _WGS84_A * (1 - _WGS84_E2) / w ** 1.5  # in meters
    prime_vertical_radius = _WGS84_A / np.sqrt(w)  # in meters

    dy = np.deg2rad(lat_resolution) * meridional_radius
    dx = np.deg2rad(lon_resolution) * prime_vertical_radius * np.cos(phi)

    # Convert from square meters to square kilometers
    return np.abs(dx * dy) / 1e6


