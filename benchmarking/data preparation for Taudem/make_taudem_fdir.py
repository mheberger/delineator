"""
Re-code delineator's v4 flow-direction rasters for TauDEM.

MERIT-Hydro stores D8 flow direction as powers of two (the ESRI convention);
TauDEM uses 1-8 counter-clockwise from east. This script reads each v4
flowdir{NN}.tif (masked to its megabasin, 256x256 tiles, ZSTD), re-codes every
cell through a lookup table, and writes a TauDEM-coded copy with the same grid.
It replaces qgis_reclassify_merit_fdir_for_TauDEM.py, which needed QGIS and
read the older v3 rasters.

    MERIT  1   2   4   8  16  32  64 128 | 0 (river mouth), 247 (ocean, or
    TauDEM 1   8   7   6   5   4   3   2 |   outside the megabasin), 255 (sink)
                                         |   -> 0, the nodata value

The old script left inland sinks (255) as they were. A sink drains nowhere
either way, so no watershed changes.

Output: uint8, nodata 0. TauDEM 5.5 bundles GDAL 3.10.3, whose GeoTIFF driver
has no ZSTD or LERC, so delineator's flowdir compression can't be used here.
Layouts (--layout), compared in this folder's README:

    strip    DEFLATE level 6, one row per strip (the old fdir_taudem files)
    deflate  256x256 tiles, DEFLATE level 6
    deflate9 256x256 tiles, DEFLATE level 9
    lzma     256x256 tiles, LZMA preset 6

After writing, each file is read back and compared cell by cell with the
re-coded source, unless --no-verify.

Usage (from the repository root):
    .venv\\Scripts\\python.exe "benchmarking\\data preparation for Taudem\\make_taudem_fdir.py" ^
        --src-dir C:\\Users\\mheberger\\Documents\\watershed_app\\static\\data ^
        --dst-dir C:\\Data\\GIS\\MERITHydro\\fdir_taudem_v4 [--basins 27 62] [--layout deflate]
"""

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window

from delineator.constants import VALID_MEGABASINS

NODATA = 0
MERIT_TO_TAUDEM = {1: 1, 2: 8, 4: 7, 8: 6, 16: 5, 32: 4, 64: 3, 128: 2}
# Values that become nodata: river mouth, ocean or masked, inland sink
MERIT_NO_DIRECTION = (0, 247, 255)

LUT = np.zeros(256, dtype=np.uint8)
for merit, taudem in MERIT_TO_TAUDEM.items():
    LUT[merit] = taudem
KNOWN = np.zeros(256, dtype=bool)
KNOWN[list(MERIT_TO_TAUDEM) + list(MERIT_NO_DIRECTION)] = True

TILE = 256
LAYOUTS = {
    "strip": dict(tiled=False, blockysize=1, compress="deflate", zlevel=6),
    "deflate": dict(tiled=True, blockxsize=TILE, blockysize=TILE, compress="deflate", zlevel=6),
    "deflate9": dict(tiled=True, blockxsize=TILE, blockysize=TILE, compress="deflate", zlevel=9),
    "lzma": dict(tiled=True, blockxsize=TILE, blockysize=TILE, compress="lzma", lzma_preset=6),
}
ROWS = TILE * 16  # rows re-coded at once; a multiple of the tile size


def recode(block: np.ndarray, where: str) -> np.ndarray:
    unknown = ~KNOWN[block]
    if unknown.any():
        values = sorted(set(np.unique(block[unknown]).tolist()))
        raise ValueError(f"{where}: unexpected flow-direction values {values}")
    return LUT[block]


def convert(src_path: Path, dst_path: Path, layout: str = "deflate", verify: bool = True) -> dict:
    """Write the TauDEM-coded copy of one raster. Returns timings and sizes."""
    tmp = dst_path.with_name(dst_path.stem + ".partial.tif")
    t0 = time.perf_counter()
    with rasterio.open(src_path) as src:
        if src.count != 1 or src.dtypes[0] != "uint8":
            raise ValueError(f"{src_path}: expected one uint8 band")
        profile = dict(driver="GTiff", width=src.width, height=src.height, count=1, dtype="uint8",
                       crs=src.crs, transform=src.transform, nodata=NODATA, num_threads="ALL_CPUS",
                       **LAYOUTS[layout])
        with rasterio.open(tmp, "w", **profile) as dst:
            for r0 in range(0, src.height, ROWS):
                window = Window(0, r0, src.width, min(ROWS, src.height - r0))
                dst.write(recode(src.read(1, window=window), f"{src_path.name} rows {r0}+"), 1, window=window)
    t1 = time.perf_counter()
    if verify:
        with rasterio.open(src_path) as src, rasterio.open(tmp) as out:
            if (out.width, out.height, out.transform, out.crs) != (src.width, src.height, src.transform, src.crs):
                raise ValueError(f"{tmp}: grid differs from {src_path}")
            for r0 in range(0, src.height, ROWS):
                window = Window(0, r0, src.width, min(ROWS, src.height - r0))
                if not np.array_equal(out.read(1, window=window), LUT[src.read(1, window=window)]):
                    raise ValueError(f"{tmp}: rows {r0}+ differ from the re-coded source")
    tmp.replace(dst_path)
    return {"write_s": t1 - t0, "verify_s": time.perf_counter() - t1,
            "src_mb": src_path.stat().st_size / 1e6, "dst_mb": dst_path.stat().st_size / 1e6}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--src-dir", type=Path, required=True, help="folder with delineator's v4 flowdir{NN}.tif")
    ap.add_argument("--dst-dir", type=Path, required=True, help="folder for the TauDEM-coded copies")
    ap.add_argument("--basins", type=int, nargs="+", default=sorted(VALID_MEGABASINS))
    ap.add_argument("--layout", choices=list(LAYOUTS), default="deflate")
    ap.add_argument("--suffix", default="", help="added to each output name, e.g. _lzma for comparisons")
    ap.add_argument("--overwrite", action="store_true", help="replace outputs that already exist")
    ap.add_argument("--no-verify", action="store_true", help="skip the cell-by-cell check")
    args = ap.parse_args()

    args.dst_dir.mkdir(parents=True, exist_ok=True)
    total_src = total_dst = 0.0
    started = time.perf_counter()
    for basin in args.basins:
        src = args.src_dir / f"flowdir{basin}.tif"
        dst = args.dst_dir / f"flowdir{basin}{args.suffix}.tif"
        if dst.exists() and not args.overwrite:
            print(f"{dst.name}: exists, skipped (--overwrite to replace)", flush=True)
            continue
        r = convert(src, dst, args.layout, verify=not args.no_verify)
        total_src += r["src_mb"]
        total_dst += r["dst_mb"]
        print(f"{dst.name}: {r['dst_mb']:,.1f} MB (source {r['src_mb']:,.1f} MB), written in "
              f"{r['write_s']:.1f} s" + ("" if args.no_verify else f", verified in {r['verify_s']:.1f} s"),
              flush=True)
    print(f"Done in {(time.perf_counter() - started) / 60:.1f} min: {total_dst / 1e3:,.2f} GB written "
          f"(sources {total_src / 1e3:,.2f} GB), layout {args.layout}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
