"""
Tests for the validation of user-supplied CSV files (`delineate --csv`).
"""

import io

import pandas as pd
import pytest

from delineator.validation import _read_outlets_csv, _validate_and_normalize_df


def _validate(csv_text: str, **kwargs):
    """Read and validate CSV text as delineate --csv does."""
    return _validate_and_normalize_df(_read_outlets_csv(io.StringIO(csv_text)), **kwargs)


def test_synonyms_are_renamed_when_the_standard_columns_are_missing():
    """Columns such as site_id, Latitude and lng become id, lat and lon."""
    df = _validate("site_id,Latitude,lng\nA,64.7,-21.6\n")

    assert df.columns.tolist() == ["id", "lat", "lon"]
    assert df.iloc[0].tolist() == ["A", 64.7, -21.6]


@pytest.mark.parametrize("csv_text, extra_columns", [
    ("id,comid,lat,lon\nA,27000373,64.7,-21.6\nB,27000374,64.8,-21.5\n", ["comid"]),
    ("id,x,y,lat,lon\nA,1,2,64.7,-21.6\n", ["x", "y"]),
])
def test_synonyms_are_kept_as_is_when_the_standard_columns_exist(csv_text, extra_columns):
    """
    A synonym stays an ordinary column when the CSV also has the standard column.

    Before 3.0.0, comid was renamed to id beside the real id, and the two id
    columns crashed the duplicate check with an AttributeError. With x and y
    beside lat and lon, row["lon"] was a Series and every point failed.
    """
    df = _validate(csv_text)

    assert sorted(df.columns) == sorted(["id", "lat", "lon", *extra_columns])
    assert df.iloc[0][["id", "lat", "lon"]].tolist() == ["A", 64.7, -21.6]


@pytest.mark.parametrize("header, field, sources", [
    ("id,latitude,lat_dd,lon", "lat", "latitude, lat_dd"),
    ("ID,id,lat,lon", "id", "ID, id"),
])
def test_two_columns_for_one_field_are_rejected(capsys, header, field, sources):
    """Two columns that both map to one required field are ambiguous, so the CSV is rejected."""
    assert _validate(f"{header}\nA,64.7,64.7,-21.6\n") is None
    assert f"more than one column for '{field}': {sources}" in capsys.readouterr().err


@pytest.mark.parametrize("csv_text, lines", [
    ("id,lat,lon\n,64.7,-21.6\n,64.8,-21.5\n", "2, 3"),
    ("id,lat,lon\n101,64.7,-21.6\n,64.8,-21.5\n", "3"),
    ("id,lat,lon\nA,64.7,-21.6\n   ,64.8,-21.5\n", "3"),
])
def test_blank_ids_are_rejected(capsys, csv_text, lines):
    """
    Each row needs an id, and the error gives the line numbers of rows without one.

    Before 3.0.0, rows without an id all wrote to watershed_nan.gpkg, each
    replacing the last, and the blank turned the id 101 into 101.0.
    """
    assert _validate(csv_text) is None
    assert f"'id' is blank on line(s) {lines}" in capsys.readouterr().err


@pytest.mark.parametrize("blank_id", [None, "", "   "])
def test_blank_id_is_allowed_for_a_single_point(blank_id):
    """
    delineate --point without --id, or with a blank one, passes on no id, so its outputs are named without one.

    Before, --id "" wrote watershed_.gpkg.
    """
    df = _validate_and_normalize_df(pd.DataFrame([{"id": blank_id, "lat": 64.7, "lon": -21.6}]),
                                    allow_blank_id=True)

    assert df is not None
    assert df.to_dict("records")[0]["id"] is None


def test_spaces_around_ids_are_stripped():
    """Spaces around an id, as after the commas in "101 , 64.7", don't end up in its file names."""
    df = _validate("id, lat, lon\n101 , 64.7, -21.6\n  A,64.8,-21.5\n")

    assert df["id"].tolist() == ["101", "A"]
    assert df["lat"].tolist() == [64.7, 64.8]


def test_ids_that_differ_only_in_spaces_are_duplicates(capsys):
    """With the spaces stripped, "A" and "A " are the same id, so the CSV is rejected."""
    assert _validate("id,lat,lon\nA,64.7,-21.6\nA ,64.8,-21.5\n") is None
    assert "Duplicate id value(s): A" in capsys.readouterr().err


def test_rows_ending_with_a_comma_are_read_as_the_header_says():
    """
    A comma at the end of every row doesn't shift the columns.

    Before, pandas made the id column the index, so id got the latitudes,
    lat the longitudes, and lon was blank.
    """
    df = _validate("id,lat,lon\nA,64.7,-21.6,\nB,64.8,-21.5,\n")

    assert df[["id", "lat", "lon"]].values.tolist() == [["A", 64.7, -21.6], ["B", 64.8, -21.5]]


def test_empty_rows_are_dropped():
    """Rows with nothing in them, as at the end of some spreadsheet exports, are skipped, not rejected."""
    df = _validate("id,lat,lon\nA,64.7,-21.6\n,,\n,,\n")

    assert df["id"].tolist() == ["A"]


@pytest.mark.parametrize("csv_text", ["id,lat,lon\n", "id,lat,lon\n,,\n,,\n"])
def test_csv_with_no_outlet_points_is_rejected(capsys, csv_text):
    """
    A CSV with only a header, or only empty rows after it, is rejected.

    It used to pass as a table with no rows, so the CLI created the output
    directory and only then failed with "No outputs written."
    """
    assert _validate(csv_text) is None
    assert "CSV has no outlet points" in capsys.readouterr().err


@pytest.mark.parametrize("bad_id", ["River A/B", "River A\\B", "USGS:123", 'a"b', "a*b", "a?b", "a|b", "a<b>"])
def test_ids_that_cant_be_in_a_file_name_are_rejected(capsys, bad_id):
    """
    An id that can't be in a file name is rejected before any delineation.

    Before 3.0.0, "River A/B" failed at write time with a warning about a
    locked file, and on Windows "USGS:123" wrote the GeoPackage into a
    hidden NTFS stream of a file named watershed_USGS.
    """
    df = pd.DataFrame([{"id": bad_id, "lat": 64.7, "lon": -21.6}])

    assert _validate_and_normalize_df(df) is None
    assert "can't be used in file names" in capsys.readouterr().err


@pytest.mark.parametrize("ids, duplicates", [
    (["A", "A", "B"], "A"),
    (["Site", "site", "B"], "Site, site"),
])
def test_duplicate_ids_are_rejected_ignoring_case(capsys, ids, duplicates):
    """Ids must be unique, ignoring case: on Windows and macOS, A and a would write the same files."""
    df = pd.DataFrame({"id": ids, "lat": [64.7, 64.8, 64.9], "lon": [-21.6, -21.5, -21.4]})

    assert _validate_and_normalize_df(df) is None
    assert f"Duplicate id value(s): {duplicates}" in capsys.readouterr().err


def test_ids_keep_their_exact_text_and_coordinates_are_numbers():
    """
    Ids are read as text, exactly as written, and lat and lon as numbers.

    Before 3.0.0, pandas read the USGS gage number 01646500 as 1646500, and an
    id column with a blank in it as floats. "NA" was a missing value.
    """
    df = _validate("gage_id,lat,lon\n01646500,38.9497,-77.1276\n6401070,64.71072,-21.60337\nNA,64.7,-21.6\n")

    assert df["id"].tolist() == ["01646500", "6401070", "NA"]
    assert df["lat"].tolist() == [38.9497, 64.71072, 64.7]
    assert df["lon"].tolist() == [-77.1276, -21.60337, -21.6]


def test_coordinate_that_isnt_a_number_is_left_for_delineation_to_reject():
    """A typo in one coordinate doesn't reject the CSV: that point alone fails when delineated."""
    df = _validate("id,lat,lon\nA,64.7x,-21.6\nB,64.8,-21.5\n")

    assert df["lat"].tolist() == ["64.7x", "64.8"]
    assert df["lon"].tolist() == [-21.6, -21.5]
