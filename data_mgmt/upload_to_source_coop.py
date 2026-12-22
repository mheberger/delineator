"""
Upload delineator data files to Source Cooperative and build a pooch registry.

What it does
------------
1. Walks LOCAL_DIR and finds every file matching FILE_PATTERNS.
2. Computes a SHA-256 checksum for each file (needed by pooch to verify downloads).
3. Uploads each file to s3://ACCOUNT_ID/PRODUCT_ID/<relative path> through the
   Source Cooperative data proxy (https://data.source.coop), using multipart,
   parallel transfers. Files already on Source with the same contents are
   skipped, so you can simply re-run the script if it gets interrupted. A file
   with different contents is replaced. The contents are compared by ETag, a
   checksum S3 keeps for each file (see checksums_of). Sizes are not enough:
   correcting numbers in a .db file doesn't change its size.
4. Writes REGISTRY_FILE ("<relative path> sha256:<hash>" per line), which you
   ship inside the delineator package for pooch.

Replacing a data file breaks its download for the delineator releases that are
already out: they expect the old file's SHA-256. So upload corrected files only
when the release with the new constants.HASHES and DATA_DIR_NAME is ready. Set
DRY_RUN = True first, to see which files would be replaced. There may be ones
you don't expect: a program such as QGIS can write layer statistics to a .db
file when you only look at it.

One-time setup (in a terminal, not in this script)
--------------------------------------------------
a) Install the Source Cooperative CLI:
   https://github.com/source-cooperative/source-coop-cli
b) Add this to ~/.aws/config (on Windows: %USERPROFILE%\\.aws\\config):

       [profile source-coop]
       credential_process = source-coop creds
       endpoint_url = https://data.source.coop

c) Run `source-coop login` (re-run it whenever the session expires).
d) pip install boto3

Then edit the constants below and run this file from your IDE.
"""

from pathlib import Path
import hashlib
import math
import os
import shutil
import sys

import boto3
from boto3.s3.transfer import TransferConfig
from botocore import UNSIGNED
from botocore.config import Config
from botocore.exceptions import ClientError

# ---------------------------------------------------------------------------
# SETTINGS - edit these
# ---------------------------------------------------------------------------
LOCAL_DIR = Path(r"C:\Users\mheberger\Documents\watershed_app\static\data")     # folder holding the ~250 files
ACCOUNT_ID = "mghydro"                      # your Source account id (from the product URL; case-sensitive, lowercase)
PRODUCT_ID = "delineator"                   # your product id (from the product URL)
FILE_PATTERNS = ["*"]                       # e.g. ["*.gpkg", "*.zip"]; "*" = everything
AWS_PROFILE = "source-coop"                 # profile name from ~/.aws/config
ENDPOINT_URL = "https://data.source.coop"

REGISTRY_FILE = Path("registry.txt")        # output, for pooch
DRY_RUN = False                             # True = hash and compare only, no upload

MAX_CONCURRENCY = 8                         # parallel part uploads per file
CHUNK_SIZE_MB = 64                          # multipart chunk size
KNOWN_CHUNK_SIZES_MB = (5, 8, 16, 32, 64)   # chunk sizes the files on Source may have been uploaded
                                            # with, by this script or another program (5 and 8 are
                                            # common defaults). See same_contents().
# ---------------------------------------------------------------------------


def checksums_of(path: Path, chunk_size_mb: int) -> tuple[str, str]:
    """Return a file's hex SHA-256 digest, and the ETag S3 gives it if it is uploaded in chunks of this size.

    The ETag of a file uploaded in one piece, because it is smaller than a
    chunk, is its MD5. That of a file uploaded in chunks is the MD5 of the
    chunks' MD5s, then a hyphen and the number of chunks.
    """
    chunk_size = chunk_size_mb * 1024 * 1024
    sha256 = hashlib.sha256()
    md5s = []
    with path.open("rb") as f:
        while chunk := f.read(chunk_size):
            sha256.update(chunk)
            md5s.append(hashlib.md5(chunk))
    if path.stat().st_size < chunk_size:
        etag = (md5s[0] if md5s else hashlib.md5()).hexdigest()
    else:
        etag = f"{hashlib.md5(b''.join(m.digest() for m in md5s)).hexdigest()}-{len(md5s)}"
    return sha256.hexdigest(), etag


def same_contents(path: Path, etag: str, remote: str) -> bool:
    """Whether the file on Source with the ETag *remote* has the same contents as the local file.

    *etag* is the local file's, for CHUNK_SIZE_MB. If the file on Source was
    uploaded in chunks of another size, its ETag differs even when the
    contents don't, so try the known sizes that give its number of chunks.
    A file uploaded in some other way counts as different, and is uploaded
    again.
    """
    if etag == remote:
        return True
    n_chunks = int(remote.partition("-")[2] or 0)
    size_mb = path.stat().st_size / (1024 * 1024)
    return any(checksums_of(path, chunk_size_mb)[1] == remote
               for chunk_size_mb in KNOWN_CHUNK_SIZES_MB if math.ceil(size_mb / chunk_size_mb) == n_chunks)


def ensure_source_coop_on_path():
    """Make sure boto3 can run `source-coop creds` (the profile's credential_process).

    An IDE started before cargo added ~/.cargo/bin to PATH doesn't see the CLI,
    and boto3 then fails with a bare FileNotFoundError. Add that folder if needed.
    """
    if shutil.which("source-coop"):
        return
    cargo_bin = Path.home() / ".cargo" / "bin"
    if (cargo_bin / "source-coop.exe").exists() or (cargo_bin / "source-coop").exists():
        os.environ["PATH"] = f"{cargo_bin}{os.pathsep}{os.environ.get('PATH', '')}"
        return
    sys.exit(
        "Can't find the `source-coop` CLI, which boto3 runs to get credentials. "
        "Install it, or put its full path in credential_process in ~/.aws/config."
    )


def remote_etag(s3, key: str) -> str | None:
    """ETag of the object on Source, or None if it isn't there."""
    try:
        return s3.head_object(Bucket=ACCOUNT_ID, Key=key)["ETag"].strip('"')
    except ClientError as e:
        if e.response["Error"]["Code"] in ("404", "NoSuchKey", "NotFound"):
            return None
        raise


def main():
    files = sorted(
        {p for pat in FILE_PATTERNS for p in LOCAL_DIR.rglob(pat) if p.is_file()}
    )
    if not files:
        sys.exit(f"No files found in {LOCAL_DIR}")

    total_gb = sum(p.stat().st_size for p in files) / 1e9
    print(f"Found {len(files)} files, {total_gb:.1f} GB total")

    if DRY_RUN:
        # Anyone may read the public files, so this needs no credentials
        s3 = boto3.client("s3", endpoint_url=ENDPOINT_URL, region_name="us-east-1",
                          config=Config(signature_version=UNSIGNED))
    else:
        ensure_source_coop_on_path()
        session = boto3.Session(profile_name=AWS_PROFILE)
        s3 = session.client("s3", endpoint_url=ENDPOINT_URL)
    config = TransferConfig(
        multipart_threshold=CHUNK_SIZE_MB * 1024 * 1024,
        multipart_chunksize=CHUNK_SIZE_MB * 1024 * 1024,
        max_concurrency=MAX_CONCURRENCY,
    )

    registry_lines = []
    counts = {"already uploaded": 0, "new": 0, "changed": 0}
    for i, path in enumerate(files, start=1):
        rel = path.relative_to(LOCAL_DIR).as_posix()
        key = f"{PRODUCT_ID}/{rel}"
        size = path.stat().st_size

        digest, etag = checksums_of(path, CHUNK_SIZE_MB)
        registry_lines.append(f"{rel} sha256:{digest}")

        remote = remote_etag(s3, key)
        if remote is None:
            status = "new"
        else:
            status = "already uploaded" if same_contents(path, etag, remote) else "changed"
        counts[status] += 1

        prefix = f"[{i}/{len(files)}] {rel} ({size / 1e6:,.0f} MB)"
        if status == "already uploaded":
            print(f"{prefix}  already uploaded, skipping")
            continue
        if DRY_RUN:
            print(f"{prefix}  {status}, would upload (dry run)")
            continue

        print(f"{prefix}  {status}, uploading...", flush=True)
        s3.upload_file(str(path), ACCOUNT_ID, key, Config=config)
        if remote_etag(s3, key) != etag:
            print(f"    WARNING: the ETag of {rel} on Source is not the expected one. Check the uploaded file.")

    print("\n" + ", ".join(f"{n} {status}" for status, n in counts.items()))
    REGISTRY_FILE.write_text("\n".join(registry_lines) + "\n")
    print(f"Wrote {REGISTRY_FILE.resolve()}")
    print(f"Public base URL: {ENDPOINT_URL}/{ACCOUNT_ID}/{PRODUCT_ID}/")


if __name__ == "__main__":
    main()
