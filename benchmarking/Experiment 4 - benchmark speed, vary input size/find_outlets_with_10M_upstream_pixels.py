"""
Find an outlet with 10 million upstream cells in each megabasin, for
benchmarking Experiment 4.

A Python port of find_outlets_with_10M_upstream_pixels.m. For each megabasin
it reads delineator's flow-accumulation raster, accum{NN}.tif, whose values
are the number of upstream cells, and picks the cell whose accumulation is
above the target by as little as possible. Ties go to the cell MATLAB's
column-major search found first: the leftmost column, then the top row. The
outlet is the centre of that cell.

The MATLAB script masked each raster to its megabasin before searching it,
and saved the masked copy. delineator's v4 rasters are already masked
(data_mgmt/0_raster/mask_rasters.py), so this script reads them as they are.

    python find_outlets_with_10M_upstream_pixels.py [--basins 11 12 ...] [--output OUT.csv]

The CSV (expt4_outlets_upstream_cells.csv unless --output names another) has
id (800 + megabasin), lat, lng, basin, and upstream_cells, the accumulation of
the cell found. Megabasins with no cell above the target are left out.
expt4_outlets.csv, the MATLAB script's output, is kept as the benchmark used it.
"""

import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window

from delineator.constants import VALID_MEGABASINS

HERE = Path(__file__).resolve().parent

# The number of upstream cells we're looking for: 10 million
PIX = 10_000_000

# Rows read at a time: a multiple of the rasters' 256-row tiles. The widest
# raster (78,000 columns) then needs about 320 MB per read.
ROWS_PER_READ = 1024


def find_outlet(accum_path: Path, pix: int) -> dict | None:
    """Find the cell whose accumulation exceeds pix by the least."""
    best = None  # (upstream cells, col, row): tuple order is the tie-break order
    with rasterio.open(accum_path) as src:
        for row0 in range(0, src.height, ROWS_PER_READ):
            nrows = min(ROWS_PER_READ, src.height - row0)
            block = src.read(1, window=Window(0, row0, src.width, nrows))
            above = block > pix
            if not above.any():
                continue
            value = int(block[above].min())
            if best is not None and value > best[0]:
                continue
            rows, cols = np.nonzero(block == value)
            i = np.lexsort((rows, cols))[0]  # leftmost column, then top row
            candidate = (value, int(cols[i]), row0 + int(rows[i]))
            if best is None or candidate < best:
                best = candidate
        if best is None:
            return None
        value, col, row = best
        lng, lat = src.transform * (col + 0.5, row + 0.5)
    return {"lat": lat, "lng": lng, "row": row, "col": col, "upstream_cells": value}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--basins", nargs="+", type=int, default=VALID_MEGABASINS,
                        help="megabasins to search (default: all of them)")
    parser.add_argument("--pixels", type=int, default=PIX,
                        help=f"target number of upstream cells (default: {PIX:,})")
    parser.add_argument("--data-dir", type=Path,
                        help="folder with accum{NN}.tif (default: delineator_data_dir in bench_config.json)")
    parser.add_argument("--output", type=Path, default=HERE / "expt4_outlets_upstream_cells.csv",
                        help="CSV to write (default: expt4_outlets_upstream_cells.csv next to this script)")
    args = parser.parse_args()

    data_dir = args.data_dir
    if data_dir is None:
        config = json.loads((HERE / "bench_config.json").read_text())
        data_dir = Path(config["delineator_data_dir"])

    out = []
    # Lets GDAL decompress the tiles of each read on all cores
    with rasterio.Env(GDAL_NUM_THREADS="ALL_CPUS"):
        for basin in args.basins:
            start = time.perf_counter()
            outlet = find_outlet(data_dir / f"accum{basin}.tif", args.pixels)
            elapsed = time.perf_counter() - start
            if outlet is None:
                print(f"Megabasin {basin}: no cell drains more than {args.pixels:,} cells ({elapsed:.0f} s)",
                      flush=True)
                continue
            print(f"Megabasin {basin}: {outlet['upstream_cells']:,} upstream cells at "
                  f"({outlet['lat']:.6f}, {outlet['lng']:.6f}), row {outlet['row']}, "
                  f"col {outlet['col']} ({elapsed:.0f} s)", flush=True)
            out.append({
                "id": 800 + basin,
                "lat": f"{outlet['lat']:.10f}",
                "lng": f"{outlet['lng']:.10f}",
                "basin": basin,
                "upstream_cells": outlet["upstream_cells"],
            })

    with args.output.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=["id", "lat", "lng", "basin", "upstream_cells"])
        writer.writeheader()
        writer.writerows(out)
    print(f"Wrote {len(out)} outlets to {args.output}")


if __name__ == "__main__":
    main()
