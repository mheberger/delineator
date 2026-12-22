"""
Utility functions for downloading data files for delineator.
Matthew Heberger, May 2026

"""

import logging
import sys
import threading
import pooch
from pathlib import Path, PurePosixPath
import requests
from tqdm import tqdm
from urllib.parse import quote

from delineator.constants import HASHES, DATA_DIR_NAME
from delineator.settings import DelineatorConfig


logger = logging.getLogger(__name__)

# The downloads running now, by the id() of each one's _DownloadProgress, for
# the web app to show while a click waits. The web app answers requests on
# several threads, so a lock guards them.
_active_downloads: dict[int, "_DownloadProgress"] = {}
_active_downloads_lock = threading.Lock()


class _DownloadProgress:
    """
    The progress bar that pooch updates as it downloads one data file.

    Draws tqdm's bar in the console, as pooch's own bar does, and records how
    much of the file has arrived, which the web app shows on the page
    (_downloads_in_progress). Use it as a context manager around
    pooch.retrieve: the download is listed from entering it to leaving it,
    whether it succeeds or fails.

    pooch sets ``total`` to the file's size in bytes (0 if the server doesn't
    send it), calls ``update`` with each chunk's size, and when the file is
    complete, ``reset``, ``update(total)`` and ``close``.
    """

    def __init__(self, filename: str):
        self.filename = filename
        self.done = 0
        self._total = 0
        # Made once pooch has the server's answer, so a failed request draws no bar
        self._bar = None

    def __enter__(self) -> "_DownloadProgress":
        with _active_downloads_lock:
            _active_downloads[id(self)] = self
        return self

    def __exit__(self, *exc_info) -> None:
        with _active_downloads_lock:
            _active_downloads.pop(id(self), None)
        self.close()

    @property
    def total(self) -> int:
        return self._total

    @total.setter
    def total(self, value: int) -> None:
        self._total = value
        if self._bar is None:
            # As pooch draws its own: ASCII on Windows, whose consoles may lack the block characters
            self._bar = tqdm(total=value or None, ncols=79, ascii=sys.platform == "win32",
                             unit="B", unit_scale=True, leave=True)

    def update(self, n: int) -> None:
        self.done += n
        if self._bar is not None:
            self._bar.update(n)

    def reset(self) -> None:
        self.done = 0
        if self._bar is not None:
            self._bar.reset()

    def close(self) -> None:
        if self._bar is not None:
            self._bar.close()

    def status(self) -> dict:
        """
        How far the download has got: ``{"file": "flowdir23.tif", "done_mb": 340.2, "total_mb": 820.5}``.

        total_mb is None if the server didn't send the file's size.
        """
        mb = 1024 * 1024  # as _get_remote_file_size counts them
        # pooch counts whole chunks, so the last one can take the count past the size
        done = min(self.done, self._total) if self._total else self.done
        return {
            "file": self.filename,
            "done_mb": round(done / mb, 1),
            "total_mb": round(self._total / mb, 1) if self._total else None,
        }


def _downloads_in_progress() -> list[dict]:
    """The data files downloading now, oldest first, as _DownloadProgress.status() describes them."""
    with _active_downloads_lock:
        downloads = list(_active_downloads.values())
    return [download.status() for download in downloads]

# The data files are hosted on Source Cooperative, in the product
# mghydro/delineator, and served over HTTPS by its data proxy. The hosts are
# tried in order; to add a mirror, append its base URL. Every host must serve
# the files that match HASHES.
#
# All the files are in one folder, with no folder per data version. When new
# data replaces them, an older release's downloads fail its hash checks, and
# _download_file tells the user to upgrade.
DATA_URLS = (
    "https://data.source.coop/mghydro/delineator/",
)
BASE_URL = DATA_URLS[0]

# The product's web page, for browsing and downloading the files by hand
DATA_PAGE_URL = "https://source.coop/mghydro/delineator"


def _local_path(relative_path: str, config: DelineatorConfig) -> Path:
    r"""
    Return the full path to a data file.

    For the managed default directory, files live under a version-named
    subfolder, e.g. C:\Users\<USER>\AppData\Local\delineator\v5\basins73.db

    For a custom (user-supplied) directory, files live directly in it, with
    no version subfolder, e.g. D:\GIS\delineator_data\basins73.db
    """
    if config.custom_data_dir:
        return config.data_dir / relative_path
    return config.data_dir / DATA_DIR_NAME / relative_path


def _remote_url(relative_path: str, base_url: str = BASE_URL) -> str:
    """
    Returns the full download URL for a data file on one host.
    This will be something like:
      https://data.source.coop/mghydro/delineator/basins12.db
    """

    posix_path = PurePosixPath(Path(relative_path))
    return f"{base_url}{quote(str(posix_path))}"


def _get_remote_file_size(url: str) -> float | None:
    """
    Get the size of a remote file in MB without downloading it.
    Returns None if the server doesn't report a size.
    """
    try:
        response = requests.head(url, timeout=5, allow_redirects=True)
        response.raise_for_status()
        content_length = response.headers.get("Content-Length")
        if content_length:
            return int(content_length) / (1024 * 1024)  # bytes to MB
    except requests.RequestException:
        pass
    return None


def _download_file(relative_path: str, config: DelineatorConfig) -> Path | None:
    """
    Download a data file to the configured data directory.
    If auto-download is disabled or the download fails, return None.
    Uses the `pooch` library for downloading, and checks the file against
    its hash in HASHES. Tries each host in DATA_URLS in turn. If every host
    is missing the file (HTTP 404 or 410) or serves a different one (hash
    mismatch), the data has probably moved on to a newer release, so the
    warning tells the user to upgrade delineator.

    Parameters
    ----------
    relative_path : str
        The path of the data file relative to the data directory.
        For example: "rivers23.db" or "accum73.tif"

    config : DelineatorConfig dataclass object
        Specifically looking for config.data_dir, where the user
        can set a custom path to the data directory

    Returns
    -------
    a pathlib.Path object pointing to the downloaded file,
    or None if download failed
    """
    if not config.auto_download:
        logger.info("Auto-download is disabled; not downloading %s", relative_path)
        return None

    dest = _local_path(relative_path, config)
    try:
        # The first download creates the data directory
        dest.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        logger.warning(f"Could not create the data directory {dest.parent}, so {relative_path} "
                       f"can't be downloaded: {exc}")
        return None
    known_hash = HASHES[relative_path]

    # Hosts that don't have this release's copy of the file
    outdated = []

    for base_url in DATA_URLS:
        url = _remote_url(relative_path, base_url)
        file_size_mb = _get_remote_file_size(url)

        if file_size_mb is not None and file_size_mb > 100:
            logger.warning(
                f"Downloading large file ({file_size_mb:.0f} MB): {relative_path}\n"
                f"Destination: {dest}\n"
                f"This may take a few minutes. Set DELINEATOR_AUTO_DOWNLOAD=0 to disable automatic downloads."
            )
        elif file_size_mb is not None:
            logger.info(f"Downloading {relative_path} ({file_size_mb:.0f} MB)...")
        else:
            logger.info(f"Downloading {relative_path}...")

        try:
            with _DownloadProgress(relative_path) as progress:
                downloaded = pooch.retrieve(
                    url=url,
                    known_hash=known_hash,
                    fname=dest.name,
                    path=dest.parent,
                    progressbar=progress,
                )
        except requests.HTTPError as exc:
            logger.warning("Failed to download %s from %s: %s", relative_path, url, exc)
            if exc.response is not None and exc.response.status_code in (404, 410):
                outdated.append(url)
            continue
        except ValueError as exc:
            # pooch raises ValueError when the file doesn't match known_hash,
            # and deletes the download
            logger.warning("Failed to download %s from %s: %s", relative_path, url, exc)
            if "hash" in str(exc).lower():
                outdated.append(url)
            continue
        except Exception as exc:
            logger.warning("Failed to download %s from %s: %s", relative_path, url, exc)
            continue

        return Path(downloaded)

    if len(outdated) == len(DATA_URLS):
        logger.warning(
            f"The download server has no copy of {relative_path} for this version of "
            f"delineator (data version {DATA_DIR_NAME}): the file is missing, or it "
            f"doesn't match. The data has probably been updated for a newer release.\n"
            f"Upgrade delineator with:\n"
            f"  pip install --upgrade delineator"
        )
    return None
