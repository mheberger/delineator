"""
Blank out the parts of each megabasin raster that delineator never reads,
and rewrite the rasters in a layout that is smaller and faster to read.

accum{NN}.tif and flowdir{NN}.tif were built by mosaicking every 5° MERIT Hydro
tile that touches megabasin NN (see qgis_merge_*.py), so each file also holds
the land of its neighbouring megabasins. delineator only ever reads pixels
inside a unit catchment of megabasin NN: merit_detailed._split_catchment sets
every pixel outside the home catchment to 0 in memory right after reading the
window. Pixels outside the megabasin can therefore be set to a constant without
changing any result, and runs of one value compress to almost nothing.

The mask of pixels to keep for megabasin NN is the union of
  * the megabasin polygon from megabasins.db, buffered by --buffer-px pixels;
  * every unit catchment in l0_basins of basins{NN}.db, rasterized with
    all_touched=True, when that file is found in --basins-dir.
The second part makes the mask a superset of what the code can read, even
where megabasins.db and basins{NN}.db disagree at the edges. The report says
how many pixels it added beyond the megabasin polygon.

Outside the mask, accum is set to 0 (its nodata value) and flowdir to 247
(MERIT Hydro's "ocean"). Grid, extent, data type and nodata are unchanged,
and the compression is lossless.

Output layout (benchmarked on megabasin 62, November 2026):
  * 256x256 tiles. A unit catchment's read window is only about 100x100
    pixels at the median, so with the original one-row strips each read
    decompressed whole 42,000-pixel rows. 256 tiles made the three window
    reads per outlet about 10x faster (81 -> 7 ms) and the median delineate()
    call about 1.7x faster. 512 tiles were slower in the tail; 128 tiles were
    no faster and bigger.
  * flowdir: ZSTD level 9. Level 15 was only 1% smaller and 4x slower to write.
  * accum: LERC_ZSTD with MAX_Z_ERROR=0 (lossless) and ZSTD level 15, about
    20% smaller than ZSTD alone for the same read speed in practice.
  * No predictor: PREDICTOR=2 makes these files bigger.
  * Since December 2026, tiles with nothing but nodata are left out of the file
    (GDAL's SPARSE_OK), and read back as nodata. Megabasins of small islands
    (19, 39, 59 and 69) span whole oceans: 150,000 tiles, nearly all blank.
Masking plus this layout should bring the 120 rasters from 42.3 GB to roughly
17-20 GB. --strip writes the original layout (DEFLATE, one row per strip)
instead, for comparison.

Reading ZSTD and LERC_ZSTD needs a GDAL built with both, as rasterio's wheels
are (checked with rasterio 1.5.2 / GDAL 3.12).

The output files have new SHA-256 hashes, so constants.HASHES must be
regenerated (see 5_hashes/) and, if that data version has been released,
DATA_DIR_NAME bumped.

Usage (from the repo root, with the package's venv):

    python data_mgmt/0_raster/mask_rasters.py SRC_DIR DST_DIR --verify-source
    python data_mgmt/0_raster/mask_rasters.py SRC_DIR DST_DIR --basin 27 41

Matthew Heberger, November 2026
"""

import argparse
import hashlib
import os
import sys
import time
from pathlib import Path

import geopandas as gpd
import rasterio
from rasterio.features import rasterize
from rasterio.windows import Window
from rasterio.windows import bounds as window_bounds
from rasterio.windows import transform as window_transform
from shapely import STRtree, box

REPO = Path(__file__).resolve().parents[2]
DEFAULT_MEGABASINS = REPO / "src" / "delineator" / "data" / "megabasins.db"

# Value written outside the mask
FILL = {"accum": 0, "flowdir": 247}

# Compression for each raster (see the module docstring for the benchmarks)
COMPRESSION = {
    "accum": dict(compress="lerc_zstd", max_z_error=0, zstd_level=15),
    "flowdir": dict(compress="zstd", zstd_level=9),
}
TILE_SIZE = 256

# Rows processed at once. A multiple of the tile size.
CHUNK_ROWS = 1024


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def verify_sources(src_dir: Path, basins: list[int]) -> bool:
    """Check the source rasters against delineator.constants.HASHES."""
    from delineator.constants import HASHES

    ok = True
    for nn in basins:
        for kind in FILL:
            name = f"{kind}{nn}.tif"
            expected = HASHES.get(name)
            if expected is None:
                print(f"  {name}: not in HASHES")
                ok = False
            elif sha256(src_dir / name) != expected:
                print(f"  {name}: HASH MISMATCH, not the published file")
                ok = False
    return ok


def creation_options(kind: str, src_profile: dict, strip: bool) -> dict:
    """Copy the source profile, replacing the layout and compression."""
    p = src_profile.copy()
    for k in ("blockxsize", "blockysize", "tiled", "compress", "interleave"):
        p.pop(k, None)
    if strip:
        # The original gdal:merge layout: DEFLATE, one row per strip
        p.update(compress="deflate", tiled=False, blockysize=1)
    else:
        p.update(COMPRESSION[kind], tiled=True, blockxsize=TILE_SIZE, blockysize=TILE_SIZE)
    p["num_threads"] = "ALL_CPUS"
    p["sparse_ok"] = True
    return p


def load_catchments(basins_db: Path):
    """Unit catchment geometries from l0_basins, with an STRtree over them."""
    gdf = gpd.read_file(basins_db, layer="l0_basins", columns=[])
    geoms = gdf.geometry.values
    return geoms, STRtree(geoms)


def chunk_mask(win, transform, mega_geom, catchments):
    """
    Mask of pixels to keep for one block of rows.

    Returns (keep, n_added): n_added is the number of pixels kept only
    because a unit catchment covers them and the megabasin polygon does not.
    """
    t = window_transform(win, transform)
    shape = (int(win.height), int(win.width))
    keep = rasterize([(mega_geom, 1)], out_shape=shape, transform=t,
                     fill=0, dtype="uint8").astype(bool)
    n_added = 0
    if catchments is not None:
        geoms, tree = catchments
        left, bottom, right, top = window_bounds(win, transform)
        idx = tree.query(box(left, bottom, right, top))
        if len(idx):
            cm = rasterize(((g, 1) for g in geoms[idx]), out_shape=shape,
                           transform=t, fill=0, dtype="uint8",
                           all_touched=True).astype(bool)
            n_added = int((cm & ~keep).sum())
            keep |= cm
    return keep, n_added


def mask_megabasin(nn: int, args, mega) -> None:
    t0 = time.time()
    src_paths = {kind: args.src_dir / f"{kind}{nn}.tif" for kind in FILL}
    dst_paths = {kind: args.dst_dir / f"{kind}{nn}.tif" for kind in FILL}
    if not args.overwrite and all(p.exists() for p in dst_paths.values()):
        print(f"[{nn}] outputs exist, skipping (use --overwrite)")
        return

    sel = mega[mega["basin"] == nn]
    if len(sel) != 1:
        print(f"[{nn}] expected 1 polygon in megabasins.db, found {len(sel)}; skipping")
        return

    basins_db = args.basins_dir / f"basins{nn}.db"
    if basins_db.exists():
        catchments = load_catchments(basins_db)
        print(f"[{nn}] {len(catchments[0]):,} unit catchments from {basins_db.name}")
    else:
        catchments = None
        print(f"[{nn}] WARNING: {basins_db} not found; using the megabasin polygon only")

    srcs = {kind: rasterio.open(p) for kind, p in src_paths.items()}
    tmp_paths = {kind: p.with_name(p.name + ".tmp") for kind, p in dst_paths.items()}
    try:
        ref = srcs["accum"]
        for kind, s in srcs.items():
            if (s.transform, s.width, s.height) != (ref.transform, ref.width, ref.height):
                raise ValueError(f"{src_paths[kind].name} is not on the same grid as accum{nn}.tif")

        T = ref.transform
        mega_geom = sel.geometry.iloc[0].buffer(args.buffer_px * abs(T.a), quad_segs=2)

        dsts = {kind: rasterio.open(tmp_paths[kind], "w",
                                    **creation_options(kind, s.profile, args.strip))
                for kind, s in srcs.items()}
        n_keep = n_added = 0
        n_changed = {kind: 0 for kind in FILL}
        try:
            for row0 in range(0, ref.height, CHUNK_ROWS):
                win = Window(0, row0, ref.width, min(CHUNK_ROWS, ref.height - row0))
                keep, added = chunk_mask(win, T, mega_geom, catchments)
                n_keep += int(keep.sum())
                n_added += added
                for kind, s in srcs.items():
                    fill = FILL[kind]
                    x = s.read(1, window=win)
                    if s.nodata == fill and not (x != fill).any():
                        continue  # tiles that aren't written are nodata
                    outside = ~keep
                    n_changed[kind] += int(((x != fill) & outside).sum())
                    x[outside] = fill
                    dsts[kind].write(x, 1, window=win)
        finally:
            for d in dsts.values():
                d.close()
    except Exception:
        for p in tmp_paths.values():
            p.unlink(missing_ok=True)
        raise
    finally:
        for s in srcs.values():
            s.close()

    for kind in FILL:
        os.replace(tmp_paths[kind], dst_paths[kind])

    n_px = ref.width * ref.height
    print(f"[{nn}] kept {n_keep / n_px:.1%} of {n_px:,} pixels; "
          f"{n_added:,} kept only because a unit catchment covers them")
    for kind in FILL:
        a, b = src_paths[kind].stat().st_size, dst_paths[kind].stat().st_size
        print(f"[{nn}]   {kind}{nn}.tif: {a / 1e6:,.1f} MB -> {b / 1e6:,.1f} MB "
              f"({1 - b / a:.1%} smaller); {n_changed[kind]:,} pixels changed")
    print(f"[{nn}] done in {time.time() - t0:,.0f} s")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("src_dir", type=Path, help="folder holding accum{NN}.tif and flowdir{NN}.tif")
    ap.add_argument("dst_dir", type=Path, help="output folder (must differ from src_dir)")
    ap.add_argument("--basins-dir", type=Path,
                    help="folder holding basins{NN}.db (default: src_dir)")
    ap.add_argument("--megabasins", type=Path, default=DEFAULT_MEGABASINS,
                    help="megabasins.db (default: the package's copy)")
    ap.add_argument("--basin", type=int, nargs="+",
                    help="megabasin IDs to process (default: every accum*.tif in src_dir)")
    ap.add_argument("--buffer-px", type=float, default=2.0,
                    help="pixels of margin around the megabasin polygon (default: 2)")
    ap.add_argument("--strip", action="store_true",
                    help="write the original layout (DEFLATE, one row per strip) "
                         "instead of 256x256 tiles with ZSTD/LERC_ZSTD")
    ap.add_argument("--verify-source", action="store_true",
                    help="check source rasters against delineator.constants.HASHES first")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args(argv)

    args.basins_dir = args.basins_dir or args.src_dir
    if args.src_dir.resolve() == args.dst_dir.resolve():
        ap.error("dst_dir must differ from src_dir")
    args.dst_dir.mkdir(parents=True, exist_ok=True)

    basins = args.basin or sorted(int(p.stem[len("accum"):]) for p in args.src_dir.glob("accum*.tif"))
    if not basins:
        ap.error(f"no accum*.tif files in {args.src_dir}")

    if args.verify_source:
        print("Checking source hashes...")
        if not verify_sources(args.src_dir, basins):
            print("Source files do not match HASHES; stopping.")
            return 1

    mega = gpd.read_file(args.megabasins, layer="megabasins")
    for nn in basins:
        mask_megabasin(nn, args, mega)
    return 0


if __name__ == "__main__":
    sys.exit(main())
