"""
Validation function for user-supplied CSV files.
(This is an option with the command line function `delineate --csv outlets.csv`.)
Ensures that the CSV has the required fields, and that every id is present,
unique and usable in a file name.
"""

import logging
import re
import pandas as pd
import click

logger = logging.getLogger(__name__)

# Characters that can't be in a file name on Windows, path separators among
# them, and control characters. An id goes into its output file names, such
# as watershed_<id>.gpkg, so they are rejected on every platform: a CSV
# should work the same everywhere. (On Windows, a colon doesn't fail: it
# writes the file to an NTFS alternate data stream, which looks empty.)
# util.write_outputs checks its id and name with it too, and the command
# line the name in `delineate -o`.
_BAD_ID_CHARS = re.compile(r'[<>:"/\\|?*\x00-\x1f]')
_BAD_ID_CHARS_TEXT = '< > : " / \\ | ? *'

# How many offending values or rows an error message lists
_MAX_LISTED = 10

# Maps common synonyms/variants → canonical field name
COLUMN_SYNONYMS: dict[str, str] = {
    # id
    "id": "id",
    "site_id": "id",
    "station_id": "id",
    "gage_id": "id",
    "gauge_id": "id",
    "reach_id": "id",
    "comid": "id",
    "identifier": "id",
    # lat
    "lat": "lat",
    "latitude": "lat",
    "y": "lat",
    "lat_dd": "lat",
    "latitude_dd": "lat",
    # lon
    "lon": "lon",
    "long": "lon",
    "longitude": "lon",
    "x": "lon",
    "lon_dd": "lon",
    "lng": "lon",
    "longitude_dd": "lon",
}

REQUIRED_FIELDS = {"id", "lat", "lon"}


def _read_outlets_csv(path) -> pd.DataFrame:
    """
    Read a CSV file of outlet points, with every value as text.

    Ids keep their exact text, which names the output files. Otherwise pandas
    reads a USGS gage number such as 01646500 as 1646500, and an id column
    with a blank in it as floats (101.0). Only empty cells are missing, so an
    id such as "NA" is kept too. _validate_and_normalize_df then makes lat
    and lon numbers.

    With index_col=False, a file whose rows all end with a comma is read as
    its header says. Otherwise pandas made the first column the index and
    shifted the others left: id got the latitudes, and lon was blank.

    Raises what pandas.read_csv raises: OSError, UnicodeDecodeError for a
    file that isn't UTF-8, EmptyDataError, ParserError.
    """
    return pd.read_csv(path, dtype=str, keep_default_na=False, na_values=[""], index_col=False)


def _reject(msg: str) -> None:
    """Log a validation error and show it on the command line."""
    logger.error(msg)
    click.echo(f"Error: {msg}", err=True)


def _list_some(values) -> str:
    """Join values for an error message, listing at most _MAX_LISTED of them."""
    values = [str(v) for v in values]
    listed = ", ".join(values[:_MAX_LISTED])
    if len(values) > _MAX_LISTED:
        listed += f", ... ({len(values)} in all)"
    return listed


def _validate_and_normalize_df(df: pd.DataFrame, allow_blank_id: bool = False) -> pd.DataFrame | None:
    """
    Validate a user-supplied DataFrame, normalizing column names to canonical forms.

    Renames columns to lowercase and resolves common synonyms for ``id``, ``lat``,
    and ``lon``. A synonym is renamed only if there is no column with the
    canonical name: with both ``id`` and ``comid``, ``comid`` stays an
    ordinary column. Drops rows that are entirely empty, as spreadsheet
    exports often end with. Strips the spaces around each id, and with
    ``allow_blank_id``, makes a blank id None.

    Logs an error and returns None if:

    - a required field is missing, or more than one column maps to it
    - there are no rows, once the empty ones are dropped
    - an id is blank, unless ``allow_blank_id``
    - an id has a character that can't be in a file name
    - the ids aren't unique, ignoring case (on Windows and macOS, the outputs
      for ids ``A`` and ``a`` would be the same files)

    Parameters
    ----------
    df : pd.DataFrame
        Input DataFrame loaded from a user-supplied CSV.
    allow_blank_id : bool, optional
        Accept a missing or blank id. For ``delineate --point`` without
        ``--id``, or with ``--id ""``, whose outputs are named without one,
        as in ``watershed.gpkg``.

    Returns
    -------
    pd.DataFrame or None
        DataFrame with normalized column names, or None if validation fails.

    """
    # Normalize all column names to lowercase, stripped of whitespace
    df = df.copy()
    original_columns = list(df.columns)
    columns = [c.strip().lower() for c in original_columns]

    # Map recognized synonyms to canonical names, unless the canonical name is
    # already a column. Then each required field must come from one column.
    renamed = [
        COLUMN_SYNONYMS[c] if c in COLUMN_SYNONYMS and COLUMN_SYNONYMS[c] not in columns else c
        for c in columns
    ]
    for field in sorted(REQUIRED_FIELDS):
        sources = [orig for orig, new in zip(original_columns, renamed, strict=True) if new == field]
        if len(sources) > 1:
            _reject(f"CSV has more than one column for '{field}': {', '.join(sources)}. "
                    "Rename or remove all but one.")
            return None
    rename_map = {c: new for c, new in zip(columns, renamed, strict=True) if c != new}
    df.columns = renamed
    if rename_map:
        logger.debug("Renamed columns: %s", rename_map)

    # Check that all required fields are now present
    missing = REQUIRED_FIELDS - set(df.columns)
    if missing:
        missing_str = ", ".join(sorted(missing))
        present_str = ", ".join(df.columns.tolist())
        _reject(f"CSV is missing required field(s): {missing_str}")
        click.echo(f"  Required : {', '.join(sorted(REQUIRED_FIELDS))}", err=True)
        click.echo(f"  Found    : {present_str}", err=True)
        click.echo(
            "  Tip: column names are case-insensitive. Common synonyms such as\n"
            "  'latitude'/'lat_dd' (→ lat), 'longitude'/'lng' (→ lon), and\n"
            "  'site_id'/'station_id' (→ id) are accepted automatically.",
            err=True,
        )
        return None

    df = df.dropna(how="all")

    # A header and nothing else, or only empty rows. Rejected here, before the
    # CLI creates the output directory and then has nothing to write to it.
    if df.empty:
        _reject("CSV has no outlet points: it has a header row, but no rows with values.")
        return None

    # _read_outlets_csv reads every value as text. Make lat and lon numbers,
    # as pandas would have: if a value isn't a number, the column stays text,
    # and that point fails on its own when it is delineated.
    for field in ("lat", "lon"):
        try:
            df[field] = pd.to_numeric(df[field])
        except (ValueError, TypeError):
            pass

    # Spaces around an id, as in "101 ,64.7,-21.6", would be in its file
    # names: watershed_101 .gpkg. The object dtype keeps None as None, where
    # pandas 3's string dtype would make it NaN, and the id "nan".
    df["id"] = df["id"].map(lambda v: v.strip() if isinstance(v, str) else v).astype(object)

    # Every id must be present: rows without one would all write to the same
    # files, such as watershed_nan.gpkg, each overwriting the last.
    ids = df["id"]
    blank = ids.isna() | ids.astype(str).eq("")
    if blank.any():
        if not allow_blank_id:
            # read_csv numbers the rows from 0, so with the header on line 1, row
            # i is on line i + 2 (unless the file has empty lines, which it skips)
            lines = [i + 2 for i in df.index[blank]]
            _reject(f"CSV field 'id' is blank on line(s) {_list_some(lines)}. Every outlet "
                    "needs an id, which names its output files.")
            return None
        # A blank id is no id, so the outputs are named watershed.gpkg, not watershed_.gpkg
        df.loc[blank, "id"] = None

    # Ids name the output files, so they must be valid in a file name
    named = ids[~blank].astype(str)
    bad_ids = named[named.str.contains(_BAD_ID_CHARS)].unique()
    if len(bad_ids) > 0:
        _reject(f"Id value(s) that can't be used in file names: {_list_some(bad_ids)}. "
                f"Ids name the output files, so they can't contain {_BAD_ID_CHARS_TEXT} "
                "or control characters.")
        return None

    # Check that id values are unique, ignoring case
    duplicated_ids = named[named.str.casefold().duplicated(keep=False)].unique()
    if len(duplicated_ids) > 0:
        _reject("CSV field 'id' must contain unique values, ignoring case. "
                f"Duplicate id value(s): {_list_some(duplicated_ids)}")
        return None

    return df
