"""
Shift GeoTIFFs east by exactly 360 degrees.

Only the georeferencing changes. Each file is copied, then the x-origin in the
copy's header is edited in place, so pixel values are never read, resampled,
or recompressed. The original files are not modified.

Requires: rasterio
"""

import shutil
from pathlib import Path

import rasterio
from rasterio.transform import Affine

# ---------------------------- Settings ----------------------------
INPUT_DIR =  Path(r"C:\Data\GIS\MERITHydro\accum_tiles")
OUTPUT_DIR = Path(r"C:\Data\GIS\MERITHydro\accum_tiles\new")
PATTERN = "*.tif"        # e.g. "*.tif", "*.tiff", or "**/*.tif" for subfolders
SHIFT_DEGREES = 360.0    # positive = east, negative = west
OVERWRITE = True        # True replaces files already in OUTPUT_DIR
# ------------------------------------------------------------------


def shift_raster(src_path: Path, dst_path: Path, shift: float) -> None:
    """Copy src_path to dst_path and move the copy east by `shift` degrees."""
    with rasterio.open(src_path) as src:
        if src.crs is None:
            raise ValueError("no CRS defined, so I can't confirm units are degrees")
        if not src.crs.is_geographic:
            raise ValueError(f"CRS is projected ({src.crs}), so units are not degrees")
        if src.transform == Affine.identity():
            raise ValueError("no geotransform (ungeoreferenced, or uses GCPs/RPCs)")
        old = src.transform
        old_bounds = src.bounds

    # Affine is (a, b, c, d, e, f); c is the x-coordinate of the upper-left corner
    new = Affine(old.a, old.b, old.c + shift, old.d, old.e, old.f)

    dst_path.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src_path, dst_path)

    try:
        # The option lets GDAL edit Cloud Optimized GeoTIFFs, which it otherwise refuses
        with rasterio.open(dst_path, "r+", IGNORE_COG_LAYOUT_BREAK="YES") as dst:
            dst.transform = new

        # Reopen from disk to confirm the change was saved
        with rasterio.open(dst_path) as check:
            if check.transform != new:
                raise RuntimeError(f"transform not saved correctly: {check.transform}")
            new_bounds = check.bounds
    except Exception:
        dst_path.unlink(missing_ok=True)  # don't leave an unshifted copy behind
        raise

    print(f"OK    {src_path.name}: "
          f"lon {old_bounds.left:.6f} to {old_bounds.right:.6f}  ->  "
          f"{new_bounds.left:.6f} to {new_bounds.right:.6f}")


def main() -> None:
    if INPUT_DIR.resolve() == OUTPUT_DIR.resolve():
        raise SystemExit("INPUT_DIR and OUTPUT_DIR must be different folders.")

    files = sorted(INPUT_DIR.glob(PATTERN))
    if not files:
        raise SystemExit(f"No files matching {PATTERN!r} in {INPUT_DIR.resolve()}")

    done = skipped = failed = 0
    for src_path in files:
        dst_path = OUTPUT_DIR / src_path.relative_to(INPUT_DIR)
        if dst_path.exists() and not OVERWRITE:
            print(f"SKIP  {src_path.name}: output already exists")
            skipped += 1
            continue
        try:
            shift_raster(src_path, dst_path, SHIFT_DEGREES)
            done += 1
        except Exception as err:
            print(f"FAIL  {src_path.name}: {err}")
            failed += 1

    print(f"\nShifted {done}, skipped {skipped}, failed {failed}, of {len(files)} files.")


if __name__ == "__main__":
    main()
