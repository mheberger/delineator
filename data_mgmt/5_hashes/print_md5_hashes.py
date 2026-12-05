"""
Print MD5 hashes for files in a folder.
Matthew Heberger, 2026-12-04

Zenodo uses MD5 hashes for files. This utility script is useful for comparing
my local version of a file to the version on Zenodo.
"""

import hashlib
from pathlib import Path

folder = r"C:\Users\mheberger\Documents\watershed_app\static\data"
directory = Path(folder)

for db_file in directory.glob("basins*.db"):
    with db_file.open("rb") as f:
        digest = hashlib.file_digest(f, "md5").hexdigest()
    print(f"{db_file.name}: {digest}")