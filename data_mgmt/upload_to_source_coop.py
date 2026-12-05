"""
Upload delineator data files to Source Cooperative and build a pooch registry.

What it does
------------
1. Walks LOCAL_DIR and finds every file matching FILE_PATTERNS.
2. Computes a SHA-256 checksum for each file (needed by pooch to verify downloads).
3. Uploads each file to s3://ACCOUNT_ID/PRODUCT_ID/<relative path> through the
   Source Cooperative data proxy (https://data.source.coop), using multipart,
   parallel transfers. Files already on Source with the same size are skipped,
   so you can simply re-run the script if it gets interrupted.
4. Writes REGISTRY_FILE ("<relative path> sha256:<hash>" per line), which you
   ship inside the delineator package for pooch.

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
import os
import shutil
import sys

import boto3
from boto3.s3.transfer import TransferConfig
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
DRY_RUN = False                             # True = list + hash only, no upload

MAX_CONCURRENCY = 8                         # parallel part uploads per file
CHUNK_SIZE_MB = 64                          # multipart chunk size
# ---------------------------------------------------------------------------


def sha256_of(path: Path, block_size: int = 8 * 1024 * 1024) -> str:
    """Return the hex SHA-256 digest of a file, read in 8 MB blocks."""
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(block_size):
            h.update(chunk)
    return h.hexdigest()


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


def remote_size(s3, key: str):
    """Size in bytes of the object on Source, or None if it isn't there."""
    try:
        return s3.head_object(Bucket=ACCOUNT_ID, Key=key)["ContentLength"]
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

    # A dry run never talks to Source, so it needs no credentials.
    s3 = None
    if not DRY_RUN:
        ensure_source_coop_on_path()
        session = boto3.Session(profile_name=AWS_PROFILE)
        s3 = session.client("s3", endpoint_url=ENDPOINT_URL)
    config = TransferConfig(
        multipart_threshold=CHUNK_SIZE_MB * 1024 * 1024,
        multipart_chunksize=CHUNK_SIZE_MB * 1024 * 1024,
        max_concurrency=MAX_CONCURRENCY,
    )

    registry_lines = []
    for i, path in enumerate(files, start=1):
        rel = path.relative_to(LOCAL_DIR).as_posix()
        key = f"{PRODUCT_ID}/{rel}"
        size = path.stat().st_size

        digest = sha256_of(path)
        registry_lines.append(f"{rel} sha256:{digest}")

        prefix = f"[{i}/{len(files)}] {rel} ({size / 1e6:,.0f} MB)"
        if DRY_RUN:
            print(f"{prefix}  (dry run)")
            continue

        if remote_size(s3, key) == size:
            print(f"{prefix}  already uploaded, skipping")
            continue

        print(f"{prefix}  uploading...", flush=True)
        s3.upload_file(str(path), ACCOUNT_ID, key, Config=config)

    REGISTRY_FILE.write_text("\n".join(registry_lines) + "\n")
    print(f"\nWrote {REGISTRY_FILE.resolve()}")
    print(f"Public base URL: {ENDPOINT_URL}/{ACCOUNT_ID}/{PRODUCT_ID}/")


if __name__ == "__main__":
    main()
