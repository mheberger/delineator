"""
Build a megabasin that MERIT-Basins doesn't have, from the MERIT Hydro rasters.

MERIT-Basins leaves out Hawaii and other islands that MERIT Hydro does cover.
This script derives the same kind of vector data for them: river reaches and
unit catchments with the conventions of MERIT-Basins, in the databases that
delineator reads. MERIT Hydro's flow directions are used as they are, so there
is no DEM to condition, and the vectors match the rasters cell by cell.

How it follows MERIT-Basins (worked out from megabasin 27, Iceland):
  * A stream cell drains at least THRESHOLD_KM2 (25 km²). A reach runs from a
    channel head or a confluence down to the cell above the next confluence, or
    to the river mouth. Its unit catchment is every cell that drains to it before
    any other reach.
  * River lines join cell centers and are stored downstream end first. The first
    vertex is the confluence cell, which is in the next unit catchment; at a
    river mouth, it is the mouth's own cell.
  * `uparea` is the drainage area at the reach's last cell in its own catchment.
  * COMIDs are NN000001 and up for reaches, and NN900001 and up for the coastal
    catchments, which have no reach (see append_coastal_catchments.py).

Where it differs:
  * Coastal catchments. MERIT-Basins lumps all the land between two rivers into
    one, up to 763 km² in Iceland. An outlet in a coastal catchment snaps to the
    cell that drains the most within search_dist, so in a lump it can end up on
    a neighbouring stream. Here, every coastal basin of at least MIN_COASTAL_KM2
    is a catchment of its own, and only the smaller slopes are lumped. They are
    grouped by 8-connectivity, because D8 flow crosses corners.
  * Areas are measured on the WGS84 ellipsoid. Streams that drain almost exactly
    25 km² can therefore start a reach here and not in MERIT-Basins, or the
    reverse.
  * Where a confluence is the river mouth itself, the last reach is a single
    cell. Its line is a stub from the middle of the cell to its seaward edge.

Inland sinks (flow direction 255) are not handled: where two reaches end in one,
its cell needs a sink catchment (see find_catchment_gaps.py). Hawaii has none.

Input: flowdir{NN}.tif and accum{NN}.tif as written by 0_raster/merge_rasters.py.
Output, in OUT_DIR: basins{NN}.db, rivers{NN}.db, a copy of megabasins.db with
the new outline added, and megabasin{NN}_review.gpkg to look at in QGIS. The next
step is 0_raster/mask_rasters.py, with --basins-dir and --megabasins set to
OUT_DIR.

Usage (from the repo root, with the package's venv):

    python data_mgmt/2_catchments/build_megabasin.py 58 MERGED_DIR OUT_DIR
        --spatialite-dir "C:\\Program Files\\QGIS 3.44.12\\bin"

Matthew Heberger, December 2026
"""

import argparse
import os
import shutil
import sqlite3
import sys
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

import geopandas as gpd
import numba as nb
import numpy as np
import pandas as pd
import rasterio
import shapely
from pyproj import Geod
from rasterio.features import shapes
from rasterio.windows import Window
from scipy import ndimage
from shapely.geometry import LineString, MultiPolygon, Polygon, shape

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(HERE), str(HERE.parent / "3_rivers")]

DEFAULT_MEGABASINS = REPO / "src" / "delineator" / "data" / "megabasins.db"

THRESHOLD_KM2 = 25.0
MIN_COASTAL_KM2 = 1.0

# Simplification tolerance for the megabasin outline, in degrees (about 100 m),
# as in 4_megabasins/extend_megabasins_with_coastal.py
OUTLINE_TOL = 0.001

FDIR_OCEAN = 247
FDIR_INLAND_SINK = 255
GEOD = Geod(ellps="WGS84")

# Row and column steps for each D8 code; 0 and 255 end the flow
_STEPS = {64: (-1, 0), 128: (-1, 1), 1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1), 16: (0, -1), 32: (-1, -1)}
IS_D8 = np.zeros(256, dtype=np.bool_)
DROW = np.zeros(256, dtype=np.int64)
DCOL = np.zeros(256, dtype=np.int64)
for _code, (_dr, _dc) in _STEPS.items():
    IS_D8[_code], DROW[_code], DCOL[_code] = True, _dr, _dc


# ── Raster part. Land cells are numbered 0..n-1 in row order; arrays are per land cell. ──

@nb.njit(cache=True)
def _downstream_cells(fdir, index, rows, cols, is_d8, drow, dcol):
    """The land cell each one flows into, -1 where flow ends, -2 where it leaves the land."""
    height, width = fdir.shape
    down = np.empty(rows.size, dtype=np.int64)
    for i in range(rows.size):
        code = fdir[rows[i], cols[i]]
        if not is_d8[code]:
            down[i] = -1
            continue
        r, c = rows[i] + drow[code], cols[i] + dcol[code]
        inside = 0 <= r < height and 0 <= c < width
        down[i] = index[r, c] if inside and index[r, c] >= 0 else -2
    return down


@nb.njit(cache=True)
def _flow_order(down):
    """The cells sorted so that each comes before the one it flows into."""
    n_in = np.zeros(down.size, dtype=np.int64)
    for i in range(down.size):
        if down[i] >= 0:
            n_in[down[i]] += 1
    order = np.empty(down.size, dtype=np.int64)
    n = 0
    for i in range(down.size):
        if n_in[i] == 0:
            order[n] = i
            n += 1
    k = 0
    while k < n:
        i = down[order[k]]
        k += 1
        if i >= 0:
            n_in[i] -= 1
            if n_in[i] == 0:
                order[n] = i
                n += 1
    return order[:n]


@nb.njit(cache=True)
def _accumulate(down, order, values):
    total = values.copy()
    for i in order:
        if down[i] >= 0:
            total[down[i]] += total[i]
    return total


@nb.njit(cache=True)
def _label_links(down, order, is_stream):
    """
    Number the reaches 1, 2, ... and give each cell the reach it drains to first.

    Returns (link, outlet, basin_end): outlet[k] is the last cell of reach k, and
    basin_end[i] the cell where the flow from cell i ends. link is 0 for cells
    that reach the sea without meeting a stream.
    """
    n_streams_in = np.zeros(down.size, dtype=np.int64)
    for i in order:
        if is_stream[i] and down[i] >= 0:
            n_streams_in[down[i]] += 1
    link = np.zeros(down.size, dtype=np.int32)
    n = 0
    for i in order:
        if is_stream[i]:
            if n_streams_in[i] != 1:  # a channel head or a confluence
                n += 1
                link[i] = n
            if down[i] >= 0 and n_streams_in[down[i]] == 1:
                link[down[i]] = link[i]
    outlet = np.full(n + 1, -1, dtype=np.int64)
    basin_end = np.empty(down.size, dtype=np.int64)
    for k in range(order.size - 1, -1, -1):  # downstream cells first
        i = order[k]
        j = down[i]
        if is_stream[i] and (j < 0 or link[j] != link[i]):
            outlet[link[i]] = i
        basin_end[i] = i if j < 0 else basin_end[j]
        if link[i] == 0 and j >= 0:
            link[i] = link[j]
    return link, outlet, basin_end


@dataclass
class Land:
    """The land cells of a flow direction raster, cropped to where there is land."""
    fdir: np.ndarray
    transform: rasterio.Affine
    rows: np.ndarray
    cols: np.ndarray
    down: np.ndarray
    order: np.ndarray
    area: np.ndarray    # of each cell, km²
    uparea: np.ndarray  # what each cell drains, itself included, km²

    def centers(self, cells: np.ndarray) -> np.ndarray:
        """Coordinates (lng, lat) of the cells' centers."""
        T = self.transform
        return np.column_stack([T.c + (self.cols[cells] + 0.5) * T.a, T.f + (self.rows[cells] + 0.5) * T.e])


def cell_areas(transform: rasterio.Affine, height: int) -> np.ndarray:
    """Area of one cell in each row, in km², on the WGS84 ellipsoid."""
    north = transform.f + np.arange(height) * transform.e
    return np.array([abs(GEOD.polygon_area_perimeter([0, transform.a, transform.a, 0],
                                                     [y + transform.e, y + transform.e, y, y])[0]) / 1e6
                     for y in north])


def read_land(flowdir_path: Path, accum_path: Path | None = None, bounds=None) -> Land:
    """
    Read the flow directions, and follow them to get every cell's drainage area.

    If accum_path is given, checks that following the flow directions gives the
    upstream cell counts in that raster, for every cell. bounds (west, south,
    east, north) limits the area read.
    """
    with rasterio.open(flowdir_path) as src:
        window = Window(0, 0, src.width, src.height)
        if bounds is not None:
            window = src.window(*bounds).round_offsets().round_lengths()
        fdir = src.read(1, window=window)
        land = fdir != FDIR_OCEAN
        r, c = np.flatnonzero(land.any(axis=1)), np.flatnonzero(land.any(axis=0))
        crop = np.s_[r[0]:r[-1] + 1, c[0]:c[-1] + 1]
        fdir, land = fdir[crop], land[crop]
        window = Window(window.col_off + c[0], window.row_off + r[0], fdir.shape[1], fdir.shape[0])
        transform = src.window_transform(window)

    rows, cols = np.nonzero(land)
    index = np.full(fdir.shape, -1, dtype=np.int64)
    index[rows, cols] = np.arange(rows.size)
    down = _downstream_cells(fdir, index, rows, cols, IS_D8, DROW, DCOL)
    n_leaving = int((down == -2).sum())
    if n_leaving:
        print(f"  WARNING: {n_leaving:,} cells flow off the land without a river mouth; treated as mouths")
        down[down == -2] = -1
    order = _flow_order(down)
    if order.size != rows.size:
        raise ValueError(f"{rows.size - order.size:,} cells flow in circles")

    area = cell_areas(transform, fdir.shape[0])[rows]
    if accum_path is not None:
        counts = _accumulate(down, order, np.ones(rows.size))
        with rasterio.open(accum_path) as src:
            accum = src.read(1, window=window)[rows, cols]
        n_bad = int((accum != counts).sum())
        if n_bad:
            raise ValueError(f"{n_bad:,} cells of {accum_path.name} don't match the flow directions")
        print(f"  {accum_path.name} matches the flow directions in all {rows.size:,} land cells")
    return Land(fdir, transform, rows, cols, down, order, area, _accumulate(down, order, area))


# ── Vector part ──

def polygonize(land: Land, labels: np.ndarray) -> pd.Series:
    """One MultiPolygon for each label over 0, along the edges of the cells."""
    grid = np.zeros(land.fdir.shape, dtype=np.int32)
    grid[land.rows, land.cols] = labels
    parts: dict[int, list] = {}
    for geom, value in shapes(grid, mask=grid > 0, connectivity=4, transform=land.transform):
        parts.setdefault(int(value), []).append(shape(geom))
    return pd.Series({k: MultiPolygon(p) for k, p in sorted(parts.items())})


def _mouth_stub(land: Land, cell: int) -> LineString:
    """A line from a river mouth cell's seaward edge to its center."""
    r, c = land.rows[cell], land.cols[cell]
    height, width = land.fdir.shape
    x, y = land.centers(np.array([cell]))[0]
    for dr, dc in ((0, 1), (1, 0), (0, -1), (-1, 0), (1, 1), (1, -1), (-1, -1), (-1, 1)):
        inside = 0 <= r + dr < height and 0 <= c + dc < width
        if not inside or land.fdir[r + dr, c + dc] == FDIR_OCEAN:
            break
    return LineString([(x + dc * land.transform.a / 2, y + dr * land.transform.e / 2), (x, y)])


def build_reaches(land: Land, megabasin: int, threshold_km2: float = THRESHOLD_KM2
                  ) -> tuple[gpd.GeoDataFrame, np.ndarray, np.ndarray]:
    """
    River reaches in the layout of MERIT-Basins' river files.

    Returns (reaches, comids, basin_end): comids holds the COMID of the unit
    catchment of each land cell, 0 for the cells that drain to no reach, and
    basin_end the cell where the flow from each one ends.
    """
    is_stream = land.uparea >= threshold_km2
    link, outlet, basin_end = _label_links(land.down, land.order, is_stream)
    n = outlet.size - 1
    ends_at = land.down[outlet[1:]]
    next_link = np.concatenate([[0], np.where(ends_at >= 0, link[ends_at], 0)])
    uparea = np.concatenate([[0.0], land.uparea[outlet[1:]]])
    inflows: list[list[int]] = [[] for _ in range(n + 1)]
    for k in range(1, n + 1):
        inflows[next_link[k]].append(k)
    for ks in inflows:
        ks.sort(key=lambda k: -uparea[k])  # the main stem first

    # Number them from each river mouth up, the largest river first
    comid = np.zeros(n + 1, dtype=np.int64)
    visited = []
    stack = inflows[0][::-1]
    while stack:
        k = stack.pop()
        visited.append(k)
        comid[k] = megabasin * 1_000_000 + len(visited)
        stack.extend(inflows[k][::-1])
    assert len(visited) == n

    strahler = np.zeros(n + 1, dtype=np.int64)
    for k in reversed(visited):  # inflows before the reach they join
        orders = sorted((strahler[u] for u in inflows[k]), reverse=True)
        strahler[k] = 1 if not orders else orders[0] + (len(orders) > 1 and orders[0] == orders[1])

    # The stream cells of each reach, downstream end first
    cells = land.order[::-1]
    cells = cells[is_stream[cells]]
    cells = cells[np.argsort(link[cells], kind="stable")]
    starts = np.searchsorted(link[cells], np.arange(1, n + 2))

    records = []
    for k in visited:
        own = cells[starts[k - 1]:starts[k]]
        below = land.down[own[0]]
        path = own if below < 0 else np.concatenate([[below], own])
        line = LineString(land.centers(path)) if path.size > 1 else _mouth_stub(land, own[0])
        ups = [int(comid[u]) for u in inflows[k]]
        if len(ups) > 4:
            raise ValueError(f"{len(ups)} reaches flow into {comid[k]}; the rivers table has room for 4")
        records.append({
            "COMID": int(comid[k]), "lengthkm": round(GEOD.geometry_length(line) / 1000, 2),
            "uparea": round(float(uparea[k]), 2), "order": int(strahler[k]),
            "NextDownID": int(comid[next_link[k]]), "maxup": len(ups),
            **{f"up{i + 1}": ups[i] if i < len(ups) else 0 for i in range(4)},
            "geometry": line,
        })
    return gpd.GeoDataFrame(records, geometry="geometry", crs=4326), comid[link], basin_end


def coastal_ids(land: Land, comids: np.ndarray, basin_end: np.ndarray, megabasin: int,
                min_area_km2: float = MIN_COASTAL_KM2) -> np.ndarray:
    """COMIDs of the coastal catchments, for the land cells that drain to no reach (0 elsewhere)."""
    rest = comids == 0
    own_basin = rest & (land.uparea[basin_end] >= min_area_km2)
    # Each larger basin on its own, numbered from the largest down
    ends = np.unique(basin_end[own_basin])
    ends = ends[np.argsort(-land.uparea[ends], kind="stable")]
    number = np.zeros(comids.size, dtype=np.int64)
    number[ends] = np.arange(1, ends.size + 1)
    ids = np.where(own_basin, number[basin_end], 0)
    # The slopes between them, in connected groups
    slopes = np.zeros(land.fdir.shape, dtype=bool)
    slopes[land.rows, land.cols] = rest & ~own_basin
    groups, _ = ndimage.label(slopes, structure=np.ones((3, 3)))
    group = groups[land.rows, land.cols]
    ids = np.where(group > 0, group + ends.size, ids)
    return np.where(ids > 0, megabasin * 1_000_000 + 900_000 + ids, 0)


def build_catchments(land: Land, comids: np.ndarray) -> gpd.GeoDataFrame:
    """The unit catchments, one for each COMID over 0, with their area in km²."""
    ids, labels = np.unique(comids, return_inverse=True)
    if ids[0] != 0:  # polygonize() leaves out label 0
        ids, labels = np.concatenate([[0], ids]), labels + 1
    areas = np.bincount(labels, weights=land.area, minlength=ids.size)
    polygons = polygonize(land, labels)
    return gpd.GeoDataFrame({"comid": ids[polygons.index], "unitarea": areas[polygons.index]},
                            geometry=list(polygons), crs=4326)


def check_vectors(land: Land, reaches: gpd.GeoDataFrame, inland: gpd.GeoDataFrame,
                  coastal: gpd.GeoDataFrame) -> None:
    """Stop if the vectors don't add up."""
    both = pd.concat([inland, coastal])
    assert both.is_valid.all(), "invalid catchment polygons"
    assert reaches.is_valid.all(), "invalid river lines"
    assert both["comid"].is_unique and set(inland["comid"]) == set(reaches["COMID"])
    assert np.isclose(both["unitarea"].sum(), land.area.sum()), "the catchments don't cover the land once"
    # Cut at every cell, because a geodesic along a long east-west edge leaves the parallel
    cut = shapely.segmentize(both.geometry.values, land.transform.a * 1.01)
    geodesic = np.array([abs(GEOD.geometry_area_perimeter(g)[0]) / 1e6 for g in cut])
    assert np.allclose(geodesic, both["unitarea"], rtol=1e-8, atol=1e-8), "polygon areas differ from the cells' areas"
    # uparea is the sum of the unit catchments upstream
    total = inland.set_index("comid")["unitarea"].to_dict()
    for r in reaches[::-1].itertuples():  # upstream reaches have higher COMIDs
        assert abs(total[r.COMID] - r.uparea) < 0.006, f"uparea of {r.COMID}"
        if r.NextDownID:
            assert r.NextDownID < r.COMID
            total[r.NextDownID] += total[r.COMID]


def megabasin_outline(land: Land) -> MultiPolygon:
    """The land's outline, simplified, with no holes."""
    outline = polygonize(land, np.ones(land.rows.size, dtype=np.int32)).iloc[0]
    filled = shapely.union_all([Polygon(p.exterior) for p in outline.geoms])
    simple = shapely.make_valid(shapely.simplify(filled, OUTLINE_TOL, preserve_topology=True))
    parts = [p for p in shapely.get_parts(shapely.union_all(simple)) if isinstance(p, Polygon)]
    return MultiPolygon([Polygon(p.exterior) for p in parts])


# ── Databases ──

def write_basins_db(db_path: Path, inland: gpd.GeoDataFrame, coastal: gpd.GeoDataFrame,
                    reaches: gpd.GeoDataFrame) -> None:
    """basins{NN}.db: L0 to L4 from the inland catchments, then the coastal ones in L0 only."""
    import aggregate_basins
    from create_merit_sqlite_indexes import index_basins_db

    nextdown = reaches.set_index("COMID")["NextDownID"]
    units = inland.set_index("comid").rename_geometry("geom")
    units["nextdown"] = nextdown.reindex(units.index).astype(int)
    aggregate_basins.build_basins_db(str(db_path), units, None)

    with closing(aggregate_basins.get_db_conn(str(db_path))) as conn, conn:
        conn.executemany(
            "INSERT INTO l0_basins (comid, member_count, area_km2, nextdown, geometry) "
            "VALUES (?, 1, ?, 0, GeomFromWKB(?, 4326))",
            [(int(r.comid), round(float(r.unitarea), 2), shapely.to_wkb(r.geometry)) for r in coastal.itertuples()])
    index_basins_db(db_path)
    with closing(sqlite3.connect(db_path)) as conn:
        conn.execute("VACUUM")


def write_rivers_db(db_path: Path, reaches: gpd.GeoDataFrame, megabasin: int) -> None:
    """rivers{NN}.db"""
    from create_merit_sqlite_indexes import index_rivers_db
    from make_sqlite_rivers import init_spatialite_db, load_rivers

    with closing(init_spatialite_db(db_path)) as conn:
        load_rivers(conn, reaches.copy(), megabasin)
        conn.execute("SELECT CreateSpatialIndex('rivers', 'geometry')")
        conn.commit()
    index_rivers_db(db_path)


def write_megabasins_db(src_db: Path, dst_db: Path, outline: MultiPolygon, megabasin: int) -> None:
    """Copy megabasins.db, with the new outline added."""
    shutil.copyfile(src_db, dst_db)
    with closing(sqlite3.connect(dst_db)) as conn:
        conn.enable_load_extension(True)
        conn.load_extension("mod_spatialite")
        with conn:
            conn.execute("DELETE FROM megabasins WHERE basin = ?", (megabasin,))
            conn.execute("INSERT INTO megabasins (basin, geometry) VALUES (?, GeomFromWKB(?, 4326))",
                         (megabasin, shapely.to_wkb(outline)))
        conn.execute("VACUUM")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("megabasin", type=int, help="ID of the new megabasin, e.g. 58")
    ap.add_argument("merged_dir", type=Path, help="folder holding flowdir{NN}.tif and accum{NN}.tif")
    ap.add_argument("out_dir", type=Path, help="output folder")
    ap.add_argument("--threshold", type=float, default=THRESHOLD_KM2,
                    help="drainage area where a reach starts, km² (default: %(default)s). delineator "
                         "expects 25: see merit_detailed._MIN_INFLOW_KM2 before changing it")
    ap.add_argument("--min-coastal", type=float, default=MIN_COASTAL_KM2,
                    help="smallest coastal basin with its own catchment, km² (default: %(default)s)")
    ap.add_argument("--megabasins", type=Path, default=DEFAULT_MEGABASINS,
                    help="megabasins.db to add the outline to (default: the package's copy, which isn't changed)")
    ap.add_argument("--spatialite-dir", type=Path,
                    help="folder holding mod_spatialite and its DLLs, e.g. QGIS's bin folder")
    args = ap.parse_args(argv)

    nn = args.megabasin
    if not 11 <= nn <= 99:
        ap.error("the megabasin ID must have two digits")
    if args.megabasins.resolve() == (args.out_dir / "megabasins.db").resolve():
        ap.error("out_dir must not hold the megabasins.db being read")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.spatialite_dir:
        os.add_dll_directory(str(args.spatialite_dir))
        os.environ["PATH"] = str(args.spatialite_dir) + os.pathsep + os.environ["PATH"]

    # The messages here and in aggregate_basins.py don't fit Windows' default encoding for a log file
    sys.stdout.reconfigure(encoding="utf-8")

    print(f"[{nn}] reading the flow directions...")
    land = read_land(args.merged_dir / f"flowdir{nn}.tif", args.merged_dir / f"accum{nn}.tif")
    n_sinks = int((land.fdir == FDIR_INLAND_SINK).sum())
    if n_sinks:
        print(f"  WARNING: {n_sinks:,} inland sinks, which this script treats as river mouths")

    reaches, comids, basin_end = build_reaches(land, nn, args.threshold)
    inland = build_catchments(land, comids)
    coastal = build_catchments(land, coastal_ids(land, comids, basin_end, nn, args.min_coastal))
    check_vectors(land, reaches, inland, coastal)
    n_own = int((coastal["unitarea"] >= args.min_coastal).sum())
    print(f"[{nn}] {land.area.sum():,.0f} km² of land: {len(reaches):,} reaches and unit catchments "
          f"({inland['unitarea'].sum():,.0f} km²), {len(coastal):,} coastal catchments "
          f"({coastal['unitarea'].sum():,.0f} km², {n_own:,} of them {args.min_coastal:g} km² or more)")

    outline = megabasin_outline(land)
    print(f"[{nn}] outline: {len(outline.geoms)} polygons, {shapely.get_num_coordinates(outline):,} vertices")

    review = args.out_dir / f"megabasin{nn}_review.gpkg"
    review.unlink(missing_ok=True)
    reaches.to_file(review, layer="reaches")
    inland.to_file(review, layer="unit_catchments")
    coastal.to_file(review, layer="coastal_catchments")
    gpd.GeoDataFrame({"basin": [nn]}, geometry=[outline], crs=4326).to_file(review, layer="outline")

    write_basins_db(args.out_dir / f"basins{nn}.db", inland, coastal, reaches)
    write_rivers_db(args.out_dir / f"rivers{nn}.db", reaches, nn)
    write_megabasins_db(args.megabasins, args.out_dir / "megabasins.db", outline, nn)
    print(f"[{nn}] wrote {args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
