"""
Renames a set of MERIT raster tiles after I have shifted them 
to the east by 360 degrees
"""
from pathlib import Path
import re

PATTERN = "*.tif"        # e.g. "*.tif", "*.tiff", or "**/*.tif" for subfolders

INPUT_DIR = Path(r"C:\Data\GIS\MERITHydro\accum_tiles\new")

files = sorted(INPUT_DIR.glob(PATTERN))

for file in files:
    # extract the number between w and _ in e.g., n70w180_dir.tif
    fname = file.name

    lon = int(re.search(r"w(\d+)_", fname).group(1))
    lon_rev = -lon + 360
    fname_rev = fname.replace(f"w{lon}", f"e{lon_rev}")
    print(f'{fname}: {fname_rev}')

    path = Path(INPUT_DIR, fname)
    path.rename(INPUT_DIR / fname_rev)
