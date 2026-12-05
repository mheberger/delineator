"""
Tests for finding data files: the bundled Iceland data, and the data directory.
"""

import logging
from importlib.resources import files

import pytest

from delineator import data, settings
from delineator.constants import DATA_DIR_NAME
from delineator.data import _find_data_file, _megabasin_of
from delineator.settings import DelineatorConfig

ICELAND_FILES = ["basins27.db", "rivers27.db", "flowdir27.tif", "accum27.tif"]


def _bundled(name):
    return files("delineator").joinpath("data", name)


@pytest.mark.parametrize(("name", "basin"), [
    ("basins27.db", 27), ("rivers27.db", 27), ("flowdir27.tif", 27), ("accum27.tif", 27),
    ("accum72.tif", 72), ("basins11.db", 11),
    ("megabasins.db", None), ("basins27.db.bak", None), ("notes27.txt", None),
])
def test_megabasin_of_reads_the_id_in_a_data_file_name(name, basin):
    """The megabasin ID is the number in a data file's name, and only a data file's."""
    assert _megabasin_of(name) == basin


@pytest.mark.parametrize("name", ICELAND_FILES)
def test_iceland_files_come_from_the_package_with_a_custom_dir_that_lacks_them(tmp_path, name):
    """A custom data directory without the Iceland files uses the bundled ones, with no download."""
    config = DelineatorConfig(data_dir=tmp_path, auto_download=False)

    assert _find_data_file(name, config) == _bundled(name)


@pytest.mark.parametrize("name", ICELAND_FILES)
def test_a_custom_dirs_own_iceland_file_wins_over_the_bundled_one(tmp_path, name):
    """
    A custom data directory's copy of an Iceland file is used, as for any other megabasin.

    Before 3.0.0, any file name containing "27" always came from the package,
    so regenerated Iceland files in a custom data directory were ignored.
    """
    (tmp_path / name).write_bytes(b"regenerated")
    config = DelineatorConfig(data_dir=tmp_path, auto_download=False)

    assert _find_data_file(name, config) == tmp_path / name


def test_the_default_dir_uses_the_bundled_iceland_files(monkeypatch, tmp_path):
    """
    In the default data directory, the bundled Iceland files win.

    The default directory only has Iceland files if they were downloaded
    because the bundled ones were missing.
    """
    monkeypatch.delenv("DELINEATOR_DATA_DIR", raising=False)
    monkeypatch.setattr(settings, "user_data_dir", lambda *args, **kwargs: str(tmp_path))
    monkeypatch.setattr(data, "_STALE_WARNED", True)
    (tmp_path / DATA_DIR_NAME).mkdir()
    (tmp_path / DATA_DIR_NAME / "basins27.db").write_bytes(b"downloaded")
    config = DelineatorConfig(auto_download=False)
    assert config.custom_data_dir is False

    assert _find_data_file("basins27.db", config) == _bundled("basins27.db")


def test_a_missing_file_names_its_megabasin_in_the_download_hint(tmp_path, caplog):
    """The warning for a file that isn't there says which megabasin to download."""
    config = DelineatorConfig(data_dir=tmp_path, auto_download=False)

    with caplog.at_level(logging.WARNING, logger="delineator.data"):
        assert _find_data_file("rivers76.db", config) is None

    assert "Run `delineator_download --basin 76` to fetch the data files" in caplog.text
