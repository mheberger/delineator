"""
Merge the 5° MERIT Hydro tiles into one raster per megabasin: flow accumulation
("upg", upstream pixel count) into accum{NN}.tif, and flow direction ("dir")
into flowdir{NN}.tif.

This does the same job as qgis_merge_accum_rasters.py and
qgis_merge_flowdir_rasters.py, without QGIS: it needs only rasterio. The output
is the same as that of QGIS's gdal:merge: DEFLATE, with the tiles' data type,
covering the bounding box of the megabasin's tiles. The ocean, and places that no
tile covers, have the file's nodata value: 0 in accum (-9999 in the tiles) and
247 in flowdir.

It differs from the QGIS scripts in four ways:
  * A missing tile is an error, and the megabasin is not written. gdal_merge
    leaves out files it can't open and carries on, so the gap is easy to miss.
  * Each file is written once, from top to bottom, under a temporary name. A run
    that is interrupted doesn't leave a partial file behind.
  * Files that may be too big for a classic TIFF (4 GB) are written as BigTIFF.
  * Blocks with only ocean are left out of the file, and read back as nodata
    (GDAL's SPARSE_OK). Megabasins of small islands (19, 39, 59 and 69) span
    whole oceans.

basins_tiles.csv lists the tiles that make up each megabasin. Tiles east of 180°
(megabasins 35 and 59) are listed with longitudes past 180, e.g. n65e185 for MERIT's
n65w175. Make them with shift_rasters_360.py and rename_merit_tiles.py.

The next step is mask_rasters.py, which blanks out the neighbouring megabasins
and rewrites the files in a smaller and faster layout. It needs both rasters of a
megabasin, on the same grid, so merge both kinds from the same list.

Usage (from the repo root, with the package's venv):

    python data_mgmt/0_raster/merge_rasters.py accum TILES_DIR DST_DIR
    python data_mgmt/0_raster/merge_rasters.py flowdir TILES_DIR DST_DIR --basin 35 36

Matthew Heberger, December 2026
"""

import argparse
import csv
import os
import sys
import time
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import Affine
from rasterio.windows import Window

DEFAULT_CSV = Path(__file__).resolve().parent / "basins_tiles.csv"

# For each kind of raster: the ending of the tiles' names, the value of the ocean
# in the tiles, and its value in the output. The output value is also used where
# there is no tile, and as the file's nodata value.
KINDS = {
    "accum": dict(suffix="upg", tile_ocean=-9999, fill=0),
    "flowdir": dict(suffix="dir", tile_ocean=247, fill=247),
}

# Rows processed at once. A divisor of the tiles' 6,000 rows, so that each chunk
# reads from a single row of tiles.
CHUNK_ROWS = 1000


def read_tile_lists(csv_path: Path) -> dict[int, list[str]]:
    """The tiles of each megabasin, e.g. {11: ["n00e030", "n00e035", ...], ...}"""
    tiles: dict[int, list[str]] = {}
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != ["basin", "tile"]:
            raise ValueError(f"{csv_path}: the first line must be the header 'basin,tile'")
        for row in reader:
            names = tiles.setdefault(int(row["basin"]), [])
            if row["tile"] not in names:
                names.append(row["tile"])
    return tiles


def tile_offsets(srcs: list) -> tuple[Affine, int, int, list[tuple[int, int]]]:
    """
    Lay the tiles out on one grid that covers them all.

    Returns the grid's transform, width and height, and the (row, column) of
    each tile's upper-left pixel in it. Raises ValueError if the tiles don't fit
    on one grid, since merging them would then mean resampling.
    """
    first = srcs[0]
    dx, dy = first.transform.a, first.transform.e
    for s in srcs:
        if (s.crs, s.dtypes) != (first.crs, first.dtypes):
            raise ValueError(f"{s.name} has a different CRS or data type than {first.name}")
        if not np.allclose((s.transform.a, s.transform.e), (dx, dy), rtol=1e-9, atol=0):
            raise ValueError(f"{s.name} has a different pixel size than {first.name}")

    left = min(s.transform.c for s in srcs)
    top = max(s.transform.f for s in srcs)
    offsets = []
    for s in srcs:
        row, col = (s.transform.f - top) / dy, (s.transform.c - left) / dx
        if abs(row - round(row)) > 0.01 or abs(col - round(col)) > 0.01:
            raise ValueError(f"{s.name} is not on the same pixel grid as the other tiles")
        offsets.append((round(row), round(col)))

    width = max(col + s.width for s, (_, col) in zip(srcs, offsets, strict=True))
    height = max(row + s.height for s, (row, _) in zip(srcs, offsets, strict=True))
    return Affine(dx, 0, left, 0, dy, top), width, height, offsets


def merge_tiles(tile_paths: list[Path], dst_path: Path, tile_ocean: int, fill: int) -> None:
    """Merge the tiles into dst_path, writing the ocean (tile_ocean in the tiles) as fill."""
    tmp_path = dst_path.with_name(dst_path.name + ".tmp")
    srcs = []
    try:
        for p in tile_paths:
            srcs.append(rasterio.open(p))
        transform, width, height, offsets = tile_offsets(srcs)
        for s in srcs:
            # The flow direction tiles have no nodata value set
            if s.nodata not in (None, tile_ocean):
                raise ValueError(f"{s.name} has nodata value {s.nodata:g}, not {tile_ocean}")

        with rasterio.open(tmp_path, "w", driver="GTiff", count=1, dtype=srcs[0].dtypes[0],
                           width=width, height=height, crs=srcs[0].crs, transform=transform,
                           nodata=fill, compress="deflate", bigtiff="if_safer",
                           sparse_ok=True, num_threads="ALL_CPUS") as dst:
            for row0 in range(0, height, CHUNK_ROWS):
                n_rows = min(CHUNK_ROWS, height - row0)
                if not any(row < row0 + n_rows and row + s.height > row0
                           for s, (row, _) in zip(srcs, offsets, strict=True)):
                    continue  # no tile here: blocks that aren't written are nodata
                merged = np.full((n_rows, width), fill, dtype=dst.dtypes[0])
                for s, (row, col) in zip(srcs, offsets, strict=True):
                    # The rows of the output that this tile and this chunk share
                    start, stop = max(row0, row), min(row0 + n_rows, row + s.height)
                    if start >= stop:
                        continue
                    x = s.read(1, window=Window(0, start - row, s.width, stop - start))
                    np.copyto(merged[start - row0:stop - row0, col:col + s.width], x,
                              where=x != tile_ocean)
                dst.write(merged, 1, window=Window(0, row0, width, n_rows))
        os.replace(tmp_path, dst_path)
    except BaseException:  # Ctrl+C too
        tmp_path.unlink(missing_ok=True)
        raise
    finally:
        for s in srcs:
            s.close()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("kind", choices=KINDS, help="which raster to merge")
    ap.add_argument("tiles_dir", type=Path,
                    help="folder holding the tiles, e.g. n00e030_upg.tif (accum) or n00e030_dir.tif (flowdir)")
    ap.add_argument("dst_dir", type=Path, help="output folder, for accum{NN}.tif or flowdir{NN}.tif")
    ap.add_argument("--basin", type=int, nargs="+",
                    help="megabasin IDs to process (default: every one in the CSV file)")
    ap.add_argument("--csv", type=Path, default=DEFAULT_CSV,
                    help="list of the tiles in each megabasin (default: %(default)s)")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args(argv)

    kind = KINDS[args.kind]
    tile_lists = read_tile_lists(args.csv)
    basins = args.basin or list(tile_lists)
    unknown = [nn for nn in basins if nn not in tile_lists]
    if unknown:
        ap.error(f"not in {args.csv}: {', '.join(map(str, unknown))}")
    args.dst_dir.mkdir(parents=True, exist_ok=True)

    failed = []
    for nn in basins:
        dst_path = args.dst_dir / f"{args.kind}{nn}.tif"
        if dst_path.exists() and not args.overwrite:
            print(f"[{nn}] output exists, skipping (use --overwrite)")
            continue

        tile_paths = [args.tiles_dir / f"{tile}_{kind['suffix']}.tif" for tile in tile_lists[nn]]
        missing = [p.name for p in tile_paths if not p.exists()]
        if missing:
            print(f"[{nn}] NOT MERGED: {len(missing)} of {len(tile_paths)} tiles are missing: "
                  f"{', '.join(missing)}")
            failed.append(nn)
            continue

        print(f"[{nn}] merging {len(tile_paths)} tiles...")
        t0 = time.time()
        try:
            merge_tiles(tile_paths, dst_path, kind["tile_ocean"], kind["fill"])
        except (ValueError, rasterio.errors.RasterioError) as err:
            print(f"[{nn}] NOT MERGED: {err}")
            failed.append(nn)
            continue
        print(f"[{nn}] {dst_path.name}: {dst_path.stat().st_size / 1e6:,.1f} MB, "
              f"done in {time.time() - t0:,.0f} s")

    if failed:
        print(f"Finished, but {len(failed)} of {len(basins)} megabasins were not merged: "
              f"{', '.join(map(str, failed))}")
        return 1
    print("Finished!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
