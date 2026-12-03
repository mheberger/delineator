"""
Find the land in each megabasin that no unit catchment covers, and turn it
into candidate unit catchments.

MERIT-Basins draws a unit catchment around every river reach (streams that
drain at least 25 km²), plus the "coastal hillslopes" between the reach
catchments and the sea. Land that drains to neither is left out. Most of it
is in endorheic regions: small closed depressions that drain less than
25 km², and hillslopes that drain straight into an inland sink where the
reaches also end, without crossing a reach on the way.

For one megabasin NN, this script
  1. reads flowdir{NN}.tif in blocks of rows, and marks every land pixel
     (flow direction not 247) whose center is inside NN's outline in
     megabasins.db but inside none of the l0_basins polygons of basins{NN}.db
     (the "gap" pixels);
  2. follows the D8 flow direction from each gap pixel through the other gap
     pixels until it reaches
       * a terminal cell: an inland sink (255) or a river mouth (0);
       * the sea or the edge of the data (247);
       * an existing unit catchment, whose COMID it records;
       * land outside NN's outline that no catchment of NN covers;
  3. groups the gap pixels by the cell where that walk ends, so each group is
     the area that drains to one place, and polygonizes each group.

It writes one layer per megabasin, gaps_{NN}, to a GeoPackage for review in
QGIS, with these columns:
  gap_id      sequence number within the megabasin
  outcome     sink | mouth | sea | catchment | outside
  drains_to   COMID of the unit catchment the group drains into (outcome
              "catchment"), else 0
  n_px        number of pixels
  area_km2    ellipsoidal area of the polygon
  out_lat, out_lon   center of the group's outlet pixel (the last gap pixel
              on the walk)
  out_accum   flow accumulation (upstream pixels) at that outlet pixel
  out_uparea_km2   the same, in km²
  n_stream_px number of pixels in the group that drain at least the 25 km²
              reach threshold. For a sink catchment this should be 1, the
              sink: delineator snaps to such pixels, and treats them as
              downstream of every reach that flows in.
  n_inflow    number of unit catchments whose river reach ends in the group
  inflow      their COMIDs, largest first, comma-separated
  inflow_km2  the drainage area each brings in, km²

Nothing in basins{NN}.db is changed. append_gap_catchments.py adds the
chosen groups to l0_basins.

The rasters must still hold data under the gaps. In the masked v4 rasters
(0_raster/mask_rasters.py) they do wherever the mask's megabasin outline
covered them. The report counts pixels in NN's outline that are uncovered and
247 in flowdir: those are either the sea or land that the mask blanked.

Usage (from the repo root, with the package's venv):

    python data_mgmt/2_catchments/find_catchment_gaps.py DATA_DIR OUT.gpkg --basin 77
    python data_mgmt/2_catchments/find_catchment_gaps.py DATA_DIR OUT.gpkg

Matthew Heberger, December 2026
"""

import argparse
import sys
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
from pyproj import Geod
from rasterio.features import rasterize, shapes
from rasterio.windows import Window
from rasterio.windows import bounds as window_bounds
from rasterio.windows import transform as window_transform
from shapely import STRtree, box
from shapely.geometry import MultiPolygon, shape
from shapely.ops import unary_union

from delineator.constants import MERIT_REACH_THRESHOLD_KM2 as REACH_THRESHOLD_KM2
from delineator.util import pixel_area

REPO = Path(__file__).resolve().parents[2]
DEFAULT_MEGABASINS = REPO / "src" / "delineator" / "data" / "megabasins.db"

FDIR_MOUTH = 0
FDIR_SINK = 255
FDIR_NODATA = 247

# ESRI D8 codes, as in MERIT Hydro: code -> (row offset, column offset)
D8 = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1),
      16: (0, -1), 32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}
DROW = np.zeros(256, dtype=np.int64)
DCOL = np.zeros(256, dtype=np.int64)
for _code, (_dr, _dc) in D8.items():
    DROW[_code], DCOL[_code] = _dr, _dc
IS_D8 = np.zeros(256, dtype=bool)
IS_D8[list(D8)] = True

# How a walk from a gap pixel ends
OUTCOMES = ("sink", "mouth", "sea", "catchment", "outside")
SINK, MOUTH, SEA, CATCHMENT, OUTSIDE = range(5)

CHUNK_ROWS = 512

GEOD = Geod(ellps="WGS84")


def load_catchments(basins_db: Path):
    """COMIDs and geometries of l0_basins, with an STRtree over the geometries."""
    gdf = gpd.read_file(basins_db, layer="l0_basins", columns=["comid", "nextdown"])
    geoms = gdf.geometry.values
    return gdf["comid"].to_numpy(dtype=np.int64), geoms, STRtree(geoms),         dict(zip(gdf["comid"].astype(int), gdf["nextdown"].astype(int)))


def scan(nn: int, data_dir: Path, mega_geom, catchments):
    """
    Read the rasters block by block and collect the gap pixels.

    Returns a dict of 1-D arrays, one entry per gap pixel in row-major order:
      lin       row * width + col in the raster
      dest_lin  the downstream pixel's lin, or -1 at a terminal cell
      outcome   how the walk ends at the pixel if its downstream pixel is not
                a gap pixel (see OUTCOMES)
      comid     the COMID the pixel drains into (outcome CATCHMENT), else 0
      accum     flow accumulation at the pixel
    plus the raster transform and shape, and the count of uncovered 247
    pixels inside the outline.
    """
    comids, geoms, tree, _ = catchments
    with rasterio.open(data_dir / f"flowdir{nn}.tif") as fsrc, \
            rasterio.open(data_dir / f"accum{nn}.tif") as asrc:
        T = fsrc.transform
        H, W = fsrc.height, fsrc.width
        if (asrc.transform, asrc.width, asrc.height) != (T, W, H):
            raise ValueError(f"accum{nn}.tif is not on the same grid as flowdir{nn}.tif")

        # Only the outline's bounding box (plus one pixel) can hold gap pixels
        minx, miny, maxx, maxy = mega_geom.bounds
        c0 = max(int(np.floor((minx - T.c) / T.a)) - 1, 0)
        c1 = min(int(np.ceil((maxx - T.c) / T.a)) + 1, W)
        r0 = max(int(np.floor((maxy - T.f) / T.e)) - 1, 0)
        r1 = min(int(np.ceil((miny - T.f) / T.e)) + 1, H)

        parts = {k: [] for k in ("lin", "dest_lin", "outcome", "comid", "accum",
                                 "blank_lin", "blank_edge", "in_comid", "in_accum", "in_dest")}
        n_blank = 0
        for top in range(r0, r1, CHUNK_ROWS):
            bottom = min(top + CHUNK_ROWS, r1)
            # Read one extra row above and below, and one column each side,
            # so that every gap pixel's downstream neighbour is in the block.
            hr0, hr1 = max(top - 1, 0), min(bottom + 1, H)
            hc0, hc1 = max(c0 - 1, 0), min(c1 + 1, W)
            win = Window(hc0, hr0, hc1 - hc0, hr1 - hr0)
            t = window_transform(win, T)
            shp = (int(win.height), int(win.width))

            fd = fsrc.read(1, window=win)
            ac = asrc.read(1, window=win)
            inside = rasterize([(mega_geom, 1)], out_shape=shp, transform=t,
                               fill=0, dtype="uint8").astype(bool)
            covered = np.zeros(shp, dtype=np.int64)
            idx = tree.query(box(*window_bounds(win, T)))
            if len(idx):
                covered = rasterize(zip(geoms[idx], comids[idx]), out_shape=shp,
                                    transform=t, fill=0, dtype="int32").astype(np.int64)
            gap = inside & (covered == 0)
            land_gap = gap & (fd != FDIR_NODATA)

            # Gap pixels in this block's own rows (not the extra halo rows)
            core = np.zeros(shp, dtype=bool)
            core[top - hr0: bottom - hr0, :] = True
            # Uncovered 247 pixels in the outline: the sea, or land the
            # raster mask blanked. Note whether each touches land outside
            # the outline (the sea does, along the coast).
            br, bc = np.nonzero(gap & (fd == FDIR_NODATA) & core)
            n_blank += len(br)
            if len(br):
                edge = np.zeros(len(br), dtype=bool)
                for dr, dc in D8.values():
                    r2, c2 = br + dr, bc + dc
                    ok = (r2 >= 0) & (r2 < shp[0]) & (c2 >= 0) & (c2 < shp[1])
                    edge[ok] |= ~inside[r2[ok], c2[ok]]
                parts["blank_lin"].append((br + hr0).astype(np.int64) * W + (bc + hc0))
                parts["blank_edge"].append(edge)

            # Covered pixels that drain into a gap pixel
            cr, cc_ = np.nonzero((covered != 0) & core & IS_D8[fd])
            code = fd[cr, cc_]
            r2, c2 = cr + DROW[code], cc_ + DCOL[code]
            ok = (r2 >= 0) & (r2 < shp[0]) & (c2 >= 0) & (c2 < shp[1])
            cr, cc_, r2, c2 = cr[ok], cc_[ok], r2[ok], c2[ok]
            into = land_gap[r2, c2]
            if into.any():
                cr, cc_, r2, c2 = cr[into], cc_[into], r2[into], c2[into]
                parts["in_comid"].append(covered[cr, cc_])
                parts["in_accum"].append(ac[cr, cc_].astype(np.float64))
                parts["in_dest"].append((r2 + hr0).astype(np.int64) * W + (c2 + hc0))

            rr, cc = np.nonzero(land_gap & core)
            if not len(rr):
                continue

            code = fd[rr, cc]
            acc = ac[rr, cc].astype(np.float64)
            d8 = IS_D8[code]
            r2 = rr + DROW[code]
            c2 = cc + DCOL[code]
            in_block = (r2 >= 0) & (r2 < shp[0]) & (c2 >= 0) & (c2 < shp[1])
            r2c = np.clip(r2, 0, shp[0] - 1)
            c2c = np.clip(c2, 0, shp[1] - 1)

            dest_comid = np.where(d8 & in_block, covered[r2c, c2c], 0)
            dest_fd = fd[r2c, c2c]

            # Where the walk ends at this pixel, if its downstream pixel is not
            # a gap pixel. Whether it is one is decided later, from the list
            # of gap pixels, and not from this block's halo row: where the
            # outline's edge runs through pixel centers, rasterizing it gives
            # different answers for the same pixel in different windows.
            outcome = np.full(len(rr), -1, dtype=np.int8)
            outcome[code == FDIR_SINK] = SINK
            outcome[code == FDIR_MOUTH] = MOUTH
            # Any other code (there should be none) ends the walk like a sink
            outcome[~d8 & (code != FDIR_MOUTH) & (code != FDIR_SINK)] = SINK
            outcome[d8 & (dest_comid != 0)] = CATCHMENT
            outcome[d8 & (dest_comid == 0) & (~in_block | (dest_fd == FDIR_NODATA))] = SEA
            outcome[d8 & (dest_comid == 0) & in_block & (dest_fd != FDIR_NODATA)] = OUTSIDE

            g_r = rr + hr0
            g_c = cc + hc0
            lin = g_r.astype(np.int64) * W + g_c
            dest_lin = np.where(d8 & in_block, (r2 + hr0).astype(np.int64) * W + (c2 + hc0), -1)

            parts["lin"].append(lin)
            parts["dest_lin"].append(dest_lin)
            parts["outcome"].append(outcome)
            parts["comid"].append(np.where(outcome == CATCHMENT, dest_comid, 0))
            parts["accum"].append(acc)

    out = {k: (np.concatenate(v) if v else np.empty(0, dtype=np.int64)) for k, v in parts.items()}
    out.update(transform=T, width=W, height=H, n_blank=n_blank)
    return out


def find_roots(lin, dest_lin):
    """
    For every gap pixel, the position (in lin) of the last gap pixel on its
    downstream walk. lin is sorted, as scan() returns it. A pixel whose
    downstream pixel is not in lin ends its walk.
    """
    n = len(lin)
    nxt = np.arange(n)
    has = np.nonzero(dest_lin >= 0)[0]
    pos = np.minimum(np.searchsorted(lin, dest_lin[has]), n - 1)
    found = lin[pos] == dest_lin[has]
    nxt[has[found]] = pos[found]
    # Pointer jumping: after k rounds each pixel points 2**k steps downstream
    for _ in range(64):
        nn = nxt[nxt]
        if np.array_equal(nn, nxt):
            return nxt
        nxt = nn
    raise RuntimeError("the walks did not end: is there a loop in the flow directions?")


def polygonize(rows, cols, transform):
    """Polygon (or MultiPolygon) covering the given pixels."""
    rmin, cmin = rows.min(), cols.min()
    a = np.zeros((rows.max() - rmin + 1, cols.max() - cmin + 1), dtype=np.uint8)
    a[rows - rmin, cols - cmin] = 1
    t = transform * transform.translation(cmin, rmin)
    polys = [shape(g) for g, v in shapes(a, mask=a.astype(bool), transform=t,
                                         connectivity=4) if v == 1]
    geom = polys[0] if len(polys) == 1 else unary_union(polys)
    return geom


def blank_holes(blank_lin, blank_edge, W):
    """
    Group the uncovered 247 pixels into 8-connected pieces, and return the
    pieces that touch no land outside the outline, as (n_px, lin of one
    pixel). Those are not the sea along the coast: either inland water that
    MERIT Hydro marks 247, or land that the raster mask blanked.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    n = len(blank_lin)
    if n == 0:
        return []
    order = np.argsort(blank_lin)
    lin, edge = blank_lin[order], blank_edge[order]
    src, dst = [], []
    for off in (1, W - 1, W, W + 1):
        pos = np.searchsorted(lin, lin + off)
        pos = np.minimum(pos, n - 1)
        hit = lin[pos] == lin + off
        # a step of +1 or W+1 must not wrap to the next row (and W-1 not
        # to the previous column of the next row)
        col = lin % W
        if off in (1, W + 1):
            hit &= col < W - 1
        elif off == W - 1:
            hit &= col > 0
        src.append(np.nonzero(hit)[0])
        dst.append(pos[hit])
    src, dst = np.concatenate(src), np.concatenate(dst)
    g = coo_matrix((np.ones(len(src), dtype=np.int8), (src, dst)), shape=(n, n))
    k, lab = connected_components(g, directed=False)
    touches = np.bincount(lab, weights=edge.astype(float), minlength=k) > 0
    size = np.bincount(lab, minlength=k)
    first = np.full(k, -1)
    first[lab[::-1]] = np.arange(n)[::-1]
    return [(int(size[i]), int(lin[first[i]])) for i in np.nonzero(~touches)[0]]


def find_gaps(nn: int, args, mega) -> gpd.GeoDataFrame | None:
    t0 = time.time()
    sel = mega[mega["basin"] == nn]
    if len(sel) != 1:
        print(f"[{nn}] expected 1 polygon in megabasins.db, found {len(sel)}; skipping")
        return None
    catchments = load_catchments(args.basins_dir / f"basins{nn}.db")
    nextdown = catchments[3]
    print(f"[{nn}] {len(catchments[0]):,} unit catchments")

    s = scan(nn, args.data_dir, sel.geometry.iloc[0], catchments)
    n = len(s["lin"])
    T, W = s["transform"], s["width"]
    res = abs(T.e)
    print(f"[{nn}] {n:,} gap pixels; {s['n_blank']:,} uncovered 247 pixels in the "
          f"outline ({time.time() - t0:,.0f} s)")

    holes = blank_holes(s["blank_lin"], s["blank_edge"].astype(bool), W)
    if holes:
        big = sorted(holes, reverse=True)[:5]
        where = ", ".join(f"{n_px} px at {T.f + T.e * (b // W + 0.5):.4f},{T.c + T.a * (b % W + 0.5):.4f}"
                          for n_px, b in big)
        print(f"[{nn}] WARNING: {len(holes):,} pieces of 247 inside the outline, "
              f"{sum(h[0] for h in holes):,} px in all, touch no land outside it. "
              f"Largest: {where}")
    if n == 0:
        return None

    root = find_roots(s["lin"], s["dest_lin"])
    roots, label = np.unique(root, return_inverse=True)
    if np.any(s["outcome"][roots] < 0):
        raise RuntimeError("a walk ended on a pixel with no outcome")

    rows = s["lin"] // W
    cols = s["lin"] % W

    # Unit catchments whose river reach ends in a group: a pixel of theirs
    # that drains into the group carries at least the reach threshold.
    inflow = {}
    if len(s["in_dest"]):
        # An inflow pixel picked from a block's halo row may drain into a
        # pixel that is not a gap pixel after all (see scan); drop those.
        pos = np.minimum(np.searchsorted(s["lin"], s["in_dest"]), n - 1)
        ok = s["lin"][pos] == s["in_dest"]
        lab = label[pos[ok]]
        lat = T.f + T.e * (s["in_dest"][ok] // W + 0.5)
        km2 = s["in_accum"][ok] * np.array([pixel_area(y, res, res) for y in lat])
        for g, c, a in zip(lab, s["in_comid"][ok], km2):
            if a >= REACH_THRESHOLD_KM2:
                key = (int(g), int(c))
                inflow[key] = max(inflow.get(key, 0.0), float(a))
    by_group = {}
    for (g, c), a in inflow.items():
        by_group.setdefault(g, []).append((c, a))
    seen = {}
    for g, lst in by_group.items():
        for c, a in lst:
            seen.setdefault(c, []).append(g)
            if nextdown.get(c, 0) != 0:
                print(f"[{nn}] NOTE: {c} (nextdown {nextdown[c]}) carries {a:,.1f} km2 into group {g}")
    for c, gs in seen.items():
        if len(gs) > 1:
            print(f"[{nn}] NOTE: {c} carries the reach threshold into {len(gs)} groups")

    order = np.argsort(label, kind="stable")
    bounds = np.searchsorted(label[order], np.arange(len(roots) + 1))

    recs = []
    for i, rt in enumerate(roots):
        members = order[bounds[i]:bounds[i + 1]]
        if len(members) < args.min_px:
            continue
        geom = polygonize(rows[members], cols[members], T)
        if not isinstance(geom, MultiPolygon):
            geom = MultiPolygon([geom])
        x, y = T * (cols[rt] + 0.5, rows[rt] + 0.5)
        ins = sorted(by_group.get(i, []), key=lambda ca: -ca[1])
        px_km2 = pixel_area(y, res, res)
        recs.append(dict(
            outcome=OUTCOMES[s["outcome"][rt]],
            drains_to=int(s["comid"][rt]),
            n_px=len(members),
            area_km2=round(abs(GEOD.geometry_area_perimeter(geom)[0]) / 1e6, 4),
            out_lat=round(y, 6), out_lon=round(x, 6),
            out_accum=float(s["accum"][rt]),
            out_uparea_km2=round(float(s["accum"][rt]) * px_km2, 2),
            n_stream_px=int((s["accum"][members] * px_km2 >= REACH_THRESHOLD_KM2).sum()),
            n_inflow=len(ins),
            inflow=",".join(str(c) for c, _ in ins),
            inflow_km2=",".join(f"{a:.1f}" for _, a in ins),
            geometry=geom,
        ))
    gdf = gpd.GeoDataFrame(recs, crs="EPSG:4326")
    gdf.insert(0, "gap_id", np.arange(1, len(gdf) + 1))
    print(f"[{nn}] {len(roots):,} groups, {len(gdf):,} with at least {args.min_px} px "
          f"({time.time() - t0:,.0f} s)")
    summarize(nn, gdf)
    return gdf


def summarize(nn, gdf):
    for oc in OUTCOMES:
        g = gdf[gdf.outcome == oc]
        if len(g):
            print(f"[{nn}]   {oc:9s} {len(g):7,} groups, {g.area_km2.sum():10,.1f} km2; "
                  f"n_px median {g.n_px.median():.0f}, max {g.n_px.max():,}; "
                  f"1 px: {(g.n_px == 1).sum():,}; with a reach flowing in: "
                  f"{(g.n_inflow > 0).sum():,}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("data_dir", type=Path, help="folder holding flowdir{NN}.tif and accum{NN}.tif")
    ap.add_argument("out", type=Path, help="output GeoPackage, one layer gaps_{NN} per megabasin")
    ap.add_argument("--basins-dir", type=Path, help="folder holding basins{NN}.db (default: data_dir)")
    ap.add_argument("--megabasins", type=Path, default=DEFAULT_MEGABASINS,
                    help="megabasins.db (default: the package's copy)")
    ap.add_argument("--basin", type=int, nargs="+", help="megabasin IDs (default: all 60)")
    ap.add_argument("--min-px", type=int, default=1,
                    help="leave out groups smaller than this many pixels (default: 1, keep all)")
    args = ap.parse_args(argv)
    args.basins_dir = args.basins_dir or args.data_dir

    if args.basin:
        basins = args.basin
    else:
        from delineator.constants import VALID_MEGABASINS
        basins = VALID_MEGABASINS

    mega = gpd.read_file(args.megabasins, layer="megabasins")
    for nn in basins:
        gdf = find_gaps(nn, args, mega)
        if gdf is not None and len(gdf):
            gdf.to_file(args.out, layer=f"gaps_{nn}", driver="GPKG")
    return 0


if __name__ == "__main__":
    sys.exit(main())
