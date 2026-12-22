"""
Command Line Interface for delineator
"""
import click
import pandas as pd
import logging
from pathlib import Path

from delineator.core import delineate, downloader, trace_downstream
from delineator.settings import DelineatorConfig, _resolve_default_data_dir
from delineator.util import write_outputs
from delineator.constants import DATA_DIR_NAME, VALID_MEGABASINS
from delineator.validation import _BAD_ID_CHARS, _BAD_ID_CHARS_TEXT, _read_outlets_csv, _validate_and_normalize_df
from delineator.serve import serve

logger = logging.getLogger(__name__)

# The file extensions that set the format in `delineate -o FILE`: those that
# write_outputs gives its files. Its geoparquet files end in .parquet.
_OUTPUT_EXTENSIONS = ("gpkg", "geojson", "json", "shp", "kml", "parquet")

# Output formats that are the same kind of file under another name
_FORMAT_ALIASES = {"json": "geojson", "geoparquet": "parquet"}


def _configure_logging() -> None:
    """
    Show the package's warnings on the console, as "WARNING:delineator.core:...".

    The commands do this as they start, and not the package when it's
    imported: a library must leave logging to the program that uses it.
    (delineator_serve's serve() does the same.)
    """
    logging.basicConfig(level=logging.WARNING)


def _check_megabasin(ctx, param, value):
    """Click callback: reject a --basin value that isn't a valid megabasin ID."""
    if value not in VALID_MEGABASINS:
        raise click.BadParameter(
            f"{value} is not a valid megabasin ID. Must be one of: "
            + ", ".join(str(b) for b in VALID_MEGABASINS)
        )
    return value


def _split_output_file(output_file: str, output_format: str | None) -> tuple[Path, str, str]:
    """
    Split `delineate -o FILE` into its folder, its name without the extension, and the output format.

    A known extension, as in kamo.geojson, sets the format; with --output-format
    as well, the two must agree. A name with no extension gets
    --output-format's, or .gpkg. Any other extension, as in site_64.71, is part
    of the name, and needs --output-format, so that a mistyped extension
    isn't silently taken for part of the name.
    """
    if not output_file.strip():
        raise click.BadParameter("is blank. Give a file name, as in -o watershed.gpkg.", param_hint="'--output'")
    path = Path(output_file).expanduser()
    if output_file.rstrip().endswith(("/", "\\")) or path.is_dir():
        raise click.BadParameter(f"{output_file} is a folder. Give a file name, as in "
                                 f"{path / 'watershed.gpkg'}, or use --output-dir.", param_hint="'--output'")
    if _BAD_ID_CHARS.search(path.name):
        # On Windows, a colon would write the outputs where they can't be seen (see validation.py)
        raise click.BadParameter(f"{path.name} can't be a file name: it can't contain {_BAD_ID_CHARS_TEXT} "
                                 "or control characters.", param_hint="'--output'")

    extension = path.suffix.lower().lstrip(".")
    if extension in _OUTPUT_EXTENSIONS:
        if output_format is not None:
            given = output_format.lower().lstrip(".")
            if _FORMAT_ALIASES.get(given, given) != _FORMAT_ALIASES.get(extension, extension):
                raise click.UsageError(f"--output {output_file} is a .{extension} file, but --output-format "
                                       f"is {output_format}. Give only one of them.")
        return path.parent, path.stem, extension

    if extension and output_format is None:
        raise click.UsageError(
            f"Can't tell the output format from the .{extension} in --output {output_file}. End the "
            "name with .gpkg, .geojson, .shp, .kml or .parquet, or give --output-format."
        )
    return path.parent, path.name, output_format or "gpkg"


@click.command()
def serve_cli():
    """
    Launches a local web server to serve the delineator app.
    with a simple point-and-click map interface.
    """
    serve()


@click.command()
@click.option("--point", nargs=2, type=float, metavar="LAT LON", help="Creates watershed for a single outlet point")
@click.option("--id", default=None, help="ID for the watershed, added to the output file names, as in"
                                          " watershed_ID.gpkg (used with --point). A file of that name"
                                          " is replaced.")
@click.option("--csv", "outlets_csv", type=click.Path(exists=True, dir_okay=False), help="CSV file of outlet points")
@click.option("--data-dir", default=None, help="Directory for delineator's input data files. "
                                               "Run `delineator_dir` to see the default.")
@click.option("--auto-download/--no-downloads", default=None, help="Automatically download data files if needed")
@click.option("--high-res/--low-res", default=True, help="In higher-resolution mode, uses raster methods"
                                                         " to find the watershed boundary around the outlet point."
                                                         " In lower-resolution mode, the script runs faster but"
                                                         " produces boundary with less accuracy near the outlet point."
                                                         " Default is True (high-res mode).")
@click.option("-o", "--output", "output_file", default=None, metavar="FILE",
              help="Output file for a single --point, as in -o kamo.gpkg; its extension sets the format."
                   " A file of that name is replaced. Formats with one file per layer put the other"
                   " layers beside it, as in kamo_rivers.geojson. Without -o, the outputs go in"
                   " --output-dir, and never replace a file: if watershed.gpkg is there, they go in"
                   " watershed_2.gpkg.")
@click.option("--output-dir", default=None, help="Directory for output files. Defaults to ./output/")
@click.option("--output-format", default=None,
              help="Output format: gpkg, geojson, shp, kml, parquet. Default is the extension of -o,"
                   " or gpkg (GeoPackage). Parquet needs pyarrow: pip install \"delineator[parquet]\"")
@click.option("--fill", type=click.BOOL, default=True, is_flag=False, flag_value=True, metavar="[true|false]",
              help="Fill interior gaps or \"donut holes\" in the watershed. On by default;"
                   " use --fill false to keep them.")
@click.option("--rivers", type=click.BOOL, default=True, is_flag=False, flag_value=True, metavar="[true|false]",
              help="Output the river network. On by default; use --rivers false to leave it out.")
@click.option("--outlets", type=click.BOOL, default=True, is_flag=False, flag_value=True, metavar="[true|false]",
              help="Output the outlet points. On by default; use --outlets false to leave them out.")
@click.option("--flowpath", is_flag=True, default=False,
              help="Trace the flow path downstream from each point to the sea or an inland sink,"
                   " instead of delineating its watershed. --fill, --rivers and --outlets do not apply.")
@click.option("--simplify", is_flag=True, help="Simplify the geometry of the watershed and rivers, or the flow path")
@click.option("--verbose", is_flag=True, default=False, help="Show more information on the script's progress")
def main(point, id, outlets_csv, data_dir, auto_download, high_res, output_file, output_dir,
         output_format, fill, rivers, outlets, flowpath, simplify, verbose):
    """Delineate watersheds from a CSV file or a single lat/lon point,
    or trace the flow paths downstream from them.

    Usage:
        delineate --help  # List options

        # Watershed, rivers and outlets for a single outlet, in output/watershed.gpkg
        # (or output/watershed_2.gpkg if that file is already there, and so on)
        delineate --point 48.834 2.263

        delineate --point 48.834 2.263 -o seine.geojson  # Name the output file; its extension sets the format

        delineate --point 48.834 2.263 --rivers false --outlets false  # Watershed only

        delineate --point 48.834 2.263 --flowpath  # Flow path from the point to the sea, instead

        # Single outlet with a variety of options
        delineate --point 48.863 2.314 --id alexandreIII --fill false --simplify --output-dir D:/Projects/watersheds --output-format geojson

        # Batch delineation of a list of outlet points in a CSV file; see docs for correct format
        delineate --csv outlets.csv

    Exits with status 1 if the input is invalid or no watershed (or flow
    path) could be found for any point, so scripts can detect failure.
    """
    _configure_logging()

    # Check that user specified either --csv or --point, not both
    if outlets_csv and point:
        raise click.UsageError("Specify either --csv or --point, not both.")
    if not outlets_csv and not point:
        raise click.UsageError("Specify either --csv or --point.")

    # -o names the one file for one point, folder and format included
    output_name = None
    if output_file is not None:
        if outlets_csv:
            raise click.UsageError("--output is for a single --point. With --csv, use --output-dir: "
                                   "the CSV's ids name the files.")
        if id is not None and id.strip():
            raise click.UsageError("Name the output with --output or --id, not both.")
        if output_dir is not None:
            raise click.UsageError("Give the folder in --output, as in -o D:/watersheds/seine.gpkg, "
                                   "not with --output-dir.")
        output_dir, output_name, output_format = _split_output_file(output_file, output_format)

    # Normalize input
    if point:
        lat, lon = point
        outlets_df = pd.DataFrame([{"id": id, "lat": lat, "lon": lon}])
    else:
        # click.Path has already checked that the file exists and isn't a folder
        try:
            outlets_df = _read_outlets_csv(outlets_csv)
        except UnicodeDecodeError as e:
            # Excel's plain "CSV (Comma delimited)" is Windows-1252, not UTF-8
            raise click.ClickException(
                f"Could not read {outlets_csv}: it isn't UTF-8 text ({e.reason}). "
                "In Excel, save it as \"CSV UTF-8 (Comma delimited)\"."
            ) from e
        except (OSError, pd.errors.EmptyDataError, pd.errors.ParserError) as e:
            raise click.ClickException(f"Could not read {outlets_csv}: {e}") from e

    # Validate input. A single point needs no id: its outputs are named without one.
    outlets_df = _validate_and_normalize_df(outlets_df, allow_blank_id=bool(point))
    if outlets_df is None:
        raise click.ClickException("Invalid input. See above for details.")

    # Get the options for the DelineatorConfig object
    config_kwargs = {
        "high_res": high_res,
        "output_format": output_format or "gpkg",
        "fill": fill,
        "rivers": rivers,
        "outlets": outlets,
        "simplify": simplify,
        "verbose": verbose,
    }

    # As given: DelineatorConfig makes them Paths, and rejects a blank one,
    # which Path() would make the working directory
    if data_dir is not None:
        config_kwargs["data_dir"] = data_dir
    if output_dir is not None:
        config_kwargs["output_dir"] = output_dir
    if auto_download is not None:
        config_kwargs["auto_download"] = auto_download

    try:
        config = DelineatorConfig(**config_kwargs)
    except (ValueError, TypeError, ImportError) as e:
        # e.g. an unknown --output-format, or parquet without pyarrow installed
        raise click.ClickException(str(e)) from e

    # Set the output directory (may not have been set by user)
    output_path = config.output_dir

    # Check before delineating, not when the first outputs are written
    if output_path.exists() and not output_path.is_dir():
        raise click.ClickException(f"The output directory is a file: {output_path}. No outputs written.")
    if not output_path.exists():
        click.echo(f"Creating output directory: {output_path}")
        try:
            output_path.mkdir(parents=True, exist_ok=True)
        except OSError as e:
            raise click.ClickException(
                f"Could not find or create the directory: {output_path} ({e}). No outputs written."
            ) from e

    # Run watershed delineation, or flow path tracing. Each file written is listed as it's written.
    num_written = _delineate_dataframe(outlets_df, config, flowpath=flowpath, name=output_name)
    if num_written == 0:
        raise click.ClickException("No outputs written.")
    if outlets_csv:
        click.echo(f"Done. Wrote the outputs for {num_written} of {len(outlets_df)} outlets to {output_path}")


@click.command()
def delineator_dir():
    """Show where the delineator Python package keeps its data files.

    Prints two paths. "Data directory" is the default location, which depends
    on the operating system, or the location in the DELINEATOR_DATA_DIR
    environment variable, if it is set. "Data files" is the folder the data
    files are actually in. For the default location, this is a version-named
    subfolder of the data directory (e.g. v4/). For DELINEATOR_DATA_DIR, it is
    the same folder. The data for Iceland (megabasin 27) is bundled with the
    package and is not in either folder.

    Usage:
        > delineator_dir
    """
    # Neither folder is created here: the first download creates them
    data_dir, is_custom = _resolve_default_data_dir()
    # Same rule as download._local_path: custom dirs are flat, the default is versioned.
    files_dir = data_dir if is_custom else data_dir / DATA_DIR_NAME
    source = " (set by DELINEATOR_DATA_DIR)" if is_custom else ""
    click.echo(f"Data directory: {data_dir}{source}")
    click.echo(f"Data files:     {files_dir}")


@click.command()
@click.option("--basin", type=int, required=True, callback=_check_megabasin,
              help="The megabasin ID, an integer from 11 to 86. Run with an invalid ID to list them all.")
@click.option("--data-dir", default=None, help="Directory for delineator's data files. "
                                               "Defaults to the system default data directory; "
                                               "run `delineator_dir` to see it.")
def delineator_download(basin, data_dir):
    """
    Download the data files needed for delineation in a megabasin.
    Use the command `delineator_dir` to get the location of the data directory.

    Usage:
        # Download the data files for megabasin 11 (E. Africa) to the default data directory
        delineator_download --basin 11

        # Download data files to your preferred location
        delineator_download --basin 11  --data-dir D:/Projects/watersheds

    Exits with status 1 if any of the files could not be found or downloaded.
    """
    _configure_logging()

    # Leave data_dir as None for the default, so the files go in its version
    # subfolder. The first download creates the directory if it doesn't exist.
    try:
        paths = downloader(int(basin), data_dir)
    except (ValueError, TypeError) as e:
        # A blank --data-dir
        raise click.ClickException(str(e)) from e
    missing = [name for name, path in (paths or {}).items() if path is None]
    if paths is None or missing:
        raise click.ClickException(
            "Could not find or download: " + (", ".join(missing) or f"data for megabasin {basin}")
        )


def _delineate_dataframe(outlets_df, config: DelineatorConfig, flowpath: bool = False,
                         name: str | None = None) -> int:
    """
    For the command line interface, delineates watersheds based on a
    dataframe of outlet points, derived from the user's CSV file or lat/lon point.

    Prints the path of each file written.

    Parameters
    ----------
    outlets_df : pandas.DataFrame
        DataFrame containing the outlet points. Must have columns "lat", "lon", and "id".

    config : DelineatorConfig

    flowpath : bool
        Trace the flow path downstream from each point instead of
        delineating its watershed, and write only the "flowpath" layer.

    name : str, optional
        The output file name, without its folder or extension, from
        `delineate -o`. Only for a single point: every outlet would write to it.

    Returns
    -------
    int
        The number of outlets whose outputs were written to disk.

    """
    num_outputs_written = 0
    # Not iterrows(): its rows are Series of one dtype, so a numeric id beside
    # float coordinates came out as a float, and 101 named watershed_101.0.gpkg
    for row in outlets_df.to_dict("records"):
        lat, lon = row["lat"], row["lon"]
        id = row["id"]
        if flowpath:
            flowpath_gdf = trace_downstream(lat, lon, config)
            if flowpath_gdf is None:
                logger.warning(f"No flow path found for point {id} ({lat}, {lon}).")
                continue
            layers = {"flowpath_gdf": flowpath_gdf}
        else:
            watershed_gdf, rivers_gdf, outlets_gdf = delineate(lat, lon, config)
            if watershed_gdf is None:
                logger.warning(f"No watershed found for point {id} ({lat}, {lon}).")
                continue
            layers = {"watershed_gdf": watershed_gdf, "rivers_gdf": rivers_gdf, "outlets_gdf": outlets_gdf}
        # A name the user chose (-o, --id, or the CSV's ids) replaces a file of that
        # name. The default name never does: the second run writes watershed_2.gpkg.
        overwrite = name is not None or id is not None
        try:
            paths = write_outputs(config=config, id=id, name=name, overwrite=overwrite, **layers)
        except (OSError, RuntimeError) as e:
            # Most often an output file is open in another program (QGIS, ArcGIS),
            # which locks it on Windows. pyogrio raises PermissionError for that, and
            # its own RuntimeError subclasses for other GDAL write failures.
            reason = f"{e.strerror}: {e.filename}" if isinstance(e, OSError) and e.filename else str(e)
            logger.warning(f"Could not write outputs for outlet {lat}, {lon}. {reason}. "
                           "If the file is open in another program, close it and try again.")
            continue
        for path in paths:
            click.echo(f"Wrote {path}")
        num_outputs_written += 1

    return num_outputs_written
