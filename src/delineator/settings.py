"""
Configuration settings for the `delineator` package

The `DelineatorConfig` is used by several functions in the `delineator` package
including:

  - `delineator.core.delineate`
  - `delineator.core.downloader`
  - `delineator.util.write_outputs`
  - `delineator.cli._delineate_dataframe`

Allows the user to specify various options for the watershed delineation process
such as the output format, whether to include rivers, directory locations, etc.
"""
import difflib
import importlib.util
import logging
import math
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any
from platformdirs import user_data_dir

from delineator.constants import PARQUET_OUTPUT_FORMATS, SUPPORTED_OUTPUT_FORMATS

logger = logging.getLogger(__name__)


def _require_pyarrow() -> None:
    """
    Raise ImportError, with an install hint, if pyarrow is not installed.

    geopandas writes GeoParquet through pyarrow, which delineator offers as
    the optional extra ``delineator[parquet]`` rather than a required
    dependency, since it adds about 90 MB to an install.
    """
    if importlib.util.find_spec("pyarrow") is None:
        raise ImportError(
            "Parquet output needs the pyarrow package. "
            'Install it with: pip install "delineator[parquet]"'
        )


def _default_auto_download() -> bool:
    """
    The DELINEATOR_AUTO_DOWNLOAD environment variable as a bool: True if unset or blank.

    Case and surrounding spaces are ignored. That matters on Windows, where
    ``set DELINEATOR_AUTO_DOWNLOAD=false && delineate ...`` keeps the space
    before ``&&`` in the value. Any other value than true/false, 1/0, yes/no
    or on/off is taken as false, with a warning: someone who set the variable
    most likely meant to turn downloads off, and they can be several GB.
    """
    raw = os.environ.get("DELINEATOR_AUTO_DOWNLOAD", "")
    value = raw.strip().lower()
    if value in ("", "1", "true", "yes", "on"):
        return True
    if value not in ("0", "false", "no", "off"):
        logger.warning(f"DELINEATOR_AUTO_DOWNLOAD={raw!r} is not true or false (or 1/0, yes/no, "
                       f"on/off), so automatic downloads are off.")
    return False


def _resolve_default_data_dir() -> tuple[Path, bool]:
    """
    Return ``(data_dir, is_custom)``: the DELINEATOR_DATA_DIR environment
    variable if set to a non-blank value (custom, flat layout), otherwise
    the platform user-data directory (managed, versioned layout).

    This is the single source of truth for the environment-variable
    fallback; both DelineatorConfig and the delineator_dir command use it.
    It creates nothing: the first download creates the directory.
    """
    custom = os.environ.get("DELINEATOR_DATA_DIR", "").strip()
    if custom:
        return Path(custom).expanduser(), True
    return Path(user_data_dir("delineator", appauthor=False)), False


def _default_output_dir() -> Path:
    # Not created here: write_outputs creates it when it writes something.
    # Blank or padded values are handled as for DELINEATOR_DATA_DIR.
    custom = os.environ.get("DELINEATOR_OUTPUT_DIR", "").strip()
    if custom:
        return Path(custom).expanduser()
    return Path.cwd() / "output"


# The options that must be bools
_BOOL_OPTIONS = frozenset({
    "auto_download", "cache", "calc_area", "clean", "fill", "high_res", "outlets",
    "rivers", "round_coordinates", "simplify", "smooth", "snapping", "verbose",
})


@dataclass
class DelineatorConfig:
    """
    Configuration settings for watershed delineation.

    Parameters
    ----------
    auto_download : bool
        If True, the script will attempt to download needed data files for
        watershed delineation. You can also download the data files ahead of
        time; see `delineator.downloader()`.
        DEFAULT = True, unless the DELINEATOR_AUTO_DOWNLOAD environment
        variable is set to false, 0, no or off (in any case). Any value
        other than these or true, 1, yes or on also turns downloads off,
        with a warning.

    cache : bool
        If True, the script will cache the results of the dissolve operation
        for merging upstream unit catchment geometries. This will save time
        when delineating multiple watersheds whose outlets fall in the same
        unit catchment. The cache is in-memory, holds at most a few dozen
        watersheds, and can be emptied with `delineator.clear_cache()`.
        DEFAULT = False.

    calc_area : bool
        If True, the script will calculate the area of the watershed.
        Setting it to False will save a small amount of time.
        DEFAULT = True.

    clean : bool
        If True, the watershed boundary polygon will be "cleaned"
        which repairs artifacts such as seams that affect
        the appearance of the watershed polygon.
        DEFAULT = True.

    data_dir : Path or str, optional
        Directory where the script will look for data files and store downloaded
        data files needed for watershed delineation. If not provided,
        the script will use the DELINEATOR_DATA_DIR environment variable if
        set, and otherwise the platform default data directory. For example:
        Windows: C:\\Users\\<username>\\AppData\\Local\\delineator
        Linux:   ~/.local/share/delineator
        macOS:   ~/Library/Application Support/delineator
        Files in the platform default directory go in a subfolder named for
        the data version, even if you give that directory explicitly; any
        other directory you provide is used as is. A leading ~ is your home
        directory, as in "~/gis/delineator_data".

    high_res : bool
        If True, the script will split the unit catchment around
        the outlet point for greater accuracy.
        If False, the script skips this step. The result will be a watershed that is
        slightly too large, and will include some area downstream of the outlet point.
        This error may be insignificant for very large watersheds.
        DEFAULT = True.

    fill : bool
        MERIT-Hydro data tends to produce watersheds with small "donut holes" due
        to minor topological errors in the input data. If True, these holes will be
        filled in, resulting in a cleaner appearance and smaller output files.
        DEFAULT = True.

    fill_area_max : float
        Only used when fill=True. Fill holes smaller than this value, in km².
        For example, enter 10 to fill holes smaller than 10 km².
        **Set to 0 to fill all holes.**
        DEFAULT = 1.0. (Holes smaller than 1.0 km² are filled, larger ones ignored.)

    num_stream_orders : int
        Number of stream orders to include in the river network. This will only
        have an effect if rivers=True.
        Higher values will result in more detailed stream network.
        Set this to a value of 9 or greater to get every river reach available.
        DEFAULT = 4.

    outlets : bool
        If True, return the requested outlet point and, in high-res mode, the
        snapped outlet point.
        DEFAULT = True.

    output_dir : Path or str
        Directory where `write_outputs` saves the output files. Created when
        `write_outputs` first writes to it, not when the config is made.
        A leading ~ is your home directory.
        DEFAULT = the DELINEATOR_OUTPUT_DIR environment variable if set,
        otherwise an "output" folder in the current working directory.

    output_format : str
        Specify the output format for geodata files. Options are "gpkg" (default),
        "geojson" (or "json"), "shp", "kml", and "parquet" (or "geoparquet").
        Parquet needs pyarrow (``pip install "delineator[parquet]"``); without it,
        choosing parquet raises ImportError.
        DEFAULT = "gpkg".

    rivers : bool
        If True, return the river flow lines in the watershed. These will be saved
        as the "rivers" layer in the output GeoPackage, or to a separate file
        such as "rivers.shp" or "rivers.geojson", depending on  `output_format`.
        DEFAULT = True.

    round_coordinates : bool
        If True, the coordinates of the watershed and rivers will be rounded to
        6 decimal places. This will reduce the file size of the output files,
        with minimal impact on the quality of the output.
        DEFAULT = True.

    search_dist : float
        Maximum distance (in km) for two searches. If the outlet point does not
        fall inside any catchment, the nearest catchment within this distance
        is used. When snapping, the outlet moves to the nearest stream cell in
        its unit catchment, but no farther than this distance; if the nearest
        stream cell is farther away, delineation fails with a warning.
        Must be greater than 0 and at most 50 km.
        DEFAULT = 5.0 (km)

    simplify : bool
        If True, the watershed boundary and rivers will be simplified using
        the Douglas-Peucker algorithm. This will result in a smaller file size,
        and also less of a jagged "staircase" appearance in the output.
        DEFAULT = False.

    simplify_tolerance : float
        If `simplify=True`, this is the tolerance value for the simplification.
        With the Douglas-Peucker algorithm, the tolerance value is the maximum
        distance (in kilometers) that a vertex can be from the original.
        DEFAULT = 0.10 (km).

    smooth : bool
        If True, smooth the output geometries for a more natural appearance:
        rivers with centripetal Catmull-Rom splines, and the watershed
        boundary with Chaikin corner cutting. Best used together with
        `simplify=True` -- smoothing is applied after simplification, and
        without it the smoothed line faithfully traces the raster
        "staircase" instead of removing it.
        DEFAULT = False.

    snapping : bool
        If snapping=False, the script will not attempt to snap the outlet point.
        Instead, it will use the coordinates provided by the user. This is
        provided as an alternative to the built-in pour-point snapping function
        for testing or for those who wish to implement a custom snapping routine.
        An outlet outside every unit catchment, which ``search_dist`` matched to
        the nearest one, then has no watershed, and delineation fails with a
        warning. Most users should leave this option set to True for good results.
        DEFAULT = True.

    stream_threshold_km2 : float
        Minimum upstream drainage area, in km², for a grid cell to be considered
        part of a stream when snapping the outlet. Cells below this are not valid
        snap targets. The value is used as given: if no cell in the outlet's
        unit catchment reaches it, snapping fails with a warning and no
        watershed is returned. This also sets the minimum watershed size.
        The exception is a coastal unit catchment, the strip of land that
        drains straight to the sea along streams smaller than 25 km². There,
        if no stream cell is within ``search_dist``, the outlet snaps to the
        cell with the largest drainage area within ``search_dist`` instead,
        with a warning.
        If the snapped outlet drains less than 25 km² (the MERIT-Basins reach
        threshold), it is off the river reach and only the local catchment
        above it is returned; setting this below 25 makes that more likely.
        DEFAULT = 25.0 (km²)

    verbose : bool
        Set verbose=True to see messages about the progress of the script.
        This is equivalent to setting the logging level to "INFO" using
        the `logging` module. If your program has set up logging, the
        messages go to its handlers; otherwise they are printed to the
        console. Each call to `delineate` or `trace_downstream` applies its
        own setting, so a later call with verbose=False turns them off.
        With the default setting, warnings and error messages will be
        printed to the console.
        DEFAULT = False.

    """

    auto_download: bool = field(default_factory=_default_auto_download)
    cache: bool = False
    calc_area: bool = True
    clean: bool = True
    # Set with data_dir, by __setattr__. With no default, __init__ never sets
    # it, so it can't undo data_dir's setting, wherever the two are declared.
    custom_data_dir: bool = field(init=False)
    data_dir: Path | str | None = None
    fill: bool = True
    fill_area_max: float = 1.0
    high_res: bool = True
    num_stream_orders: int = 4
    output_dir: Path | str = field(default_factory=_default_output_dir)
    output_format: str = "gpkg"
    outlets: bool = True
    rivers: bool = True
    round_coordinates: bool = True
    search_dist: float = 5.0
    simplify: bool = False
    simplify_tolerance: float = 0.10  # km; ≈ the old default of 0.0008 decimal degrees
    smooth: bool = False
    snapping: bool = True
    stream_threshold_km2: float = 25.0
    verbose: bool = False

    def __setattr__(self, name: str, value: Any) -> None:
        """
        Check each option as it is set, in __init__ and afterwards.

        Configs are meant to be changed and reused between calls (see the
        README), so a new value gets the same checks and conversions as one
        given to the constructor: ``config.output_dir = "out"`` stores a
        Path, and ``config.data_dir = "D:/data"`` marks it as custom.

        A name that isn't an option, such as the typo ``config.highres``, is
        an AttributeError, as it is a TypeError in the constructor. It would
        otherwise be a new attribute that nothing reads. custom_data_dir
        can't be set: it follows from data_dir.
        """
        if name not in self.__dataclass_fields__:
            close = difflib.get_close_matches(name, self.__dataclass_fields__, n=1)
            hint = f" Did you mean {close[0]!r}?" if close else ""
            raise AttributeError(f"DelineatorConfig has no option {name!r}.{hint}")
        if name == "custom_data_dir":
            raise AttributeError("custom_data_dir follows from data_dir. Set data_dir instead.")
        if name == "data_dir":
            value, custom = self._resolve_data_dir(value)
            object.__setattr__(self, "custom_data_dir", custom)
        else:
            value = self._validated(name, value)
        object.__setattr__(self, name, value)

    def _validated(self, name: str, value: Any) -> Any:
        """Check a new value for the option *name*, and return it in its standard type."""
        if name in _BOOL_OPTIONS:
            if not isinstance(value, bool):
                raise TypeError(f"{name} must be a bool.")

        elif name == "output_dir":
            value = self._coerce_path(value, name)

        elif name == "output_format":
            if not isinstance(value, str):
                raise TypeError("output_format must be a string.")
            value = value.lower().lstrip(".")
            if value not in SUPPORTED_OUTPUT_FORMATS:
                valid_formats = ", ".join(sorted(SUPPORTED_OUTPUT_FORMATS))
                raise ValueError(
                    f"Unsupported output_format: {value!r}. "
                    f"Supported formats are: {valid_formats}."
                )
            # Fail now, not after a long delineation, if parquet can't be written
            if value in PARQUET_OUTPUT_FORMATS:
                _require_pyarrow()

        elif name == "num_stream_orders":
            # bool is a subclass of int, but True is not a number of stream orders
            if isinstance(value, bool) or not isinstance(value, int):
                raise TypeError("num_stream_orders must be an int.")
            if value < 1:
                raise ValueError("num_stream_orders must be greater than or equal to 1.")

        elif name == "fill_area_max":
            value = self._coerce_float(value, name)
            if value < 0:
                raise ValueError("fill_area_max must be greater than or equal to 0.")

        elif name == "search_dist":
            value = self._coerce_float(value, name)
            if value <= 0:
                raise ValueError("search_dist (in km) must be greater than 0.")
            if value > 50:
                raise ValueError("search_dist (in km) must be less than or equal to 50.")

        elif name == "simplify_tolerance":
            value = self._coerce_float(value, name)
            if value < 0:
                raise ValueError("simplify_tolerance must be greater than or equal to 0.")

        elif name == "stream_threshold_km2":
            value = self._coerce_float(value, name)
            if value <= 0:
                raise ValueError("stream_threshold_km2 must be greater than 0.")
            if value > 50000:
                raise ValueError("stream_threshold_km2 must be less than or equal to 50000.")

        return value

    @staticmethod
    def _coerce_path(value: Path | str, name: str) -> Path:
        """
        Return *value* as a Path, with a leading ~ expanded, as for the environment variables.

        Without the expansion, "~/out" was a folder named "~" in the working
        directory. A blank string is an error: Path("") is the working
        directory, which is rarely what was meant.
        """
        if isinstance(value, str):
            if not value.strip():
                raise ValueError(f"{name} is blank. Give a directory, or leave it out to use the default.")
            value = Path(value)
        if isinstance(value, Path):
            return value.expanduser()
        raise TypeError(f"{name} must be a pathlib.Path or string.")

    @staticmethod
    def _coerce_float(value: float | int, name: str) -> float:
        if isinstance(value, bool):
            raise TypeError(f"{name} must be a number, not bool.")
        if not isinstance(value, int | float):
            raise TypeError(f"{name} must be a number.")
        value = float(value)
        # NaN would pass every range check below, since all comparisons with
        # it are False. fill_area_max=0 already means "fill every hole".
        if not math.isfinite(value):
            raise ValueError(f"{name} must be a finite number, not {value}.")
        return value

    @classmethod
    def _resolve_data_dir(cls, data_dir: Path | str | None) -> tuple[Path, bool]:
        """
        Resolve data_dir, and whether it is user-supplied ("custom").

        Precedence:
          1. An explicit data_dir                    -> custom (flat layout)
          2. The DELINEATOR_DATA_DIR environment var  -> custom (flat layout)
          3. The platform user-data directory         -> managed default (versioned)

        For a custom directory the data files are read and written directly in
        that directory. For the managed default they live in a version-named
        subfolder (DATA_DIR_NAME) so data updates land in a fresh folder; see
        download._local_path and data._warn_stale_data. Setting data_dir to
        None after construction goes back to the default.

        A data_dir that is the same as the default is the default, with its
        layout. dataclasses.replace() and copy.replace() pass the resolved
        data_dir back in, and without this, a copy of a default config would
        look for the files outside the version subfolder and download them
        again there.

        The directory isn't created here: download._download_file creates it
        when it first downloads a file. Making a config has no side effects.
        """
        default_dir, default_is_custom = _resolve_default_data_dir()
        if data_dir is None:
            return default_dir, default_is_custom
        data_dir = cls._coerce_path(data_dir, "data_dir")
        if data_dir == default_dir:
            return default_dir, default_is_custom
        return data_dir, True
        