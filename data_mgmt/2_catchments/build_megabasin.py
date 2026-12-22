"""
Build a megabasin that MERIT-Basins doesn't have, from the MERIT Hydro rasters.

MERIT-Basins leaves out Hawaii (58) and the islands far out in the Indian (19),
Arctic (39), Pacific (59) and Atlantic (69) Oceans, which MERIT Hydro does cover.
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

The land is all that is in the megabasin's tiles, less the islands that another
megabasin's outline touches. The tiles of megabasin 55 end at 180°, which cuts
three of Fiji's islands in two, so --crossing 180 gives megabasin 59 every
drainage basin there with land east of 180°, whole, and takes it out of 55's
outline. Megabasin 55's own data files don't change.

A closed basin that drains less than 25 km² to an inland sink (flow direction
255) gets a sink catchment, as in the other megabasins (see
append_sink_catchments.py): COMID NN800001 and up. Tofua's crater, in Tonga, is
the only one so far. The script stops if a reach ends in an inland sink. That
would need more work where two or more meet in one.

Input: flowdir{NN}.tif and accum{NN}.tif as written by 0_raster/merge_rasters.py.
Output, in OUT_DIR: basins{NN}.db, rivers{NN}.db, a copy of megabasins.db with
the new outline added, and megabasin{NN}_review.gpkg to look at in QGIS. The next
step is 0_raster/mask_rasters.py, with --basins-dir and --megabasins set to
OUT_DIR.

Usage (from the repo root, with the package's venv):

    python data_mgmt/2_catchments/build_megabasin.py 58 MERGED_DIR OUT_DIR
        --spatialite-dir "C:\\Program Files\\QGIS 3.44.12\\bin"

For more than one, pass the megabasins.db of the last one with --megabasins.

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
from rasterio.features import rasterize, shapes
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

# Rows of the rasters read at once, and the size in cells of the blocks that
# decide which land is worked on together (see Land.patches)
CHUNK_ROWS = 1000
PATCH_BLOCK = 64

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

def _find_cells(keys: np.ndarray, shape: tuple[int, int], rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
    """
    The numbers of the land cells in these rows and columns, -1 where there is no land.

    keys holds row * width + column of each land cell, in increasing order.
    """
    height, width = shape
    inside = (rows >= 0) & (rows < height) & (cols >= 0) & (cols < width)
    wanted = rows * width + cols
    i = np.minimum(np.searchsorted(keys, wanted), keys.size - 1)
    return np.where(inside & (keys[i] == wanted), i, -1)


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
    """
    The land cells of a flow direction raster.

    Only land is kept, because the islands of one megabasin can be spread over a
    whole ocean. shape and transform are those of the grid, cropped to the land.
    """
    shape: tuple[int, int]
    transform: rasterio.Affine
    rows: np.ndarray
    cols: np.ndarray
    fdir: np.ndarray    # flow direction code
    down: np.ndarray
    order: np.ndarray
    area: np.ndarray    # of each cell, km²
    uparea: np.ndarray  # what each cell drains, itself included, km²

    def find(self, rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
        """The numbers of the land cells in these rows and columns, -1 where there is no land."""
        return _find_cells(self.rows * self.shape[1] + self.cols, self.shape, rows, cols)

    def patches(self):
        """
        Split the land into patches with sea between them, so that each fits on a small grid.

        Yields (cells, grid rows, grid columns, grid shape, grid transform) for
        each. Cells of different patches never touch, not even at a corner.
        """
        block_rows, block_cols = self.rows // PATCH_BLOCK, self.cols // PATCH_BLOCK
        blocks = np.zeros((block_rows.max() + 1, block_cols.max() + 1), dtype=bool)
        blocks[block_rows, block_cols] = True
        patch = ndimage.label(blocks, structure=np.ones((3, 3)))[0][block_rows, block_cols]
        cells = np.argsort(patch, kind="stable")
        for own in np.split(cells, np.flatnonzero(np.diff(patch[cells])) + 1):
            row0, col0 = self.rows[own].min(), self.cols[own].min()
            rows, cols = self.rows[own] - row0, self.cols[own] - col0
            yield (own, rows, cols, (rows.max() + 1, cols.max() + 1),
                   self.transform * rasterio.Affine.translation(col0, row0))

    def connected_groups(self, selected: np.ndarray) -> np.ndarray:
        """
        Number the groups of selected cells that touch, 1, 2, ... in the order
        of their first cells; 0 for the other cells. Corners count as touching.
        """
        group = np.zeros(self.rows.size, dtype=np.int64)
        n = 0
        for cells, rows, cols, grid_shape, _ in self.patches():
            grid = np.zeros(grid_shape, dtype=bool)
            grid[rows, cols] = selected[cells]
            labels, n_new = ndimage.label(grid, structure=np.ones((3, 3)))
            group[cells] = np.where(selected[cells], labels[rows, cols] + n, 0)
            n += n_new
        _, first, inverse = np.unique(group[selected], return_index=True, return_inverse=True)
        number = np.empty(first.size, dtype=np.int64)
        number[np.argsort(first)] = np.arange(1, first.size + 1)
        group[selected] = number[inverse]
        return group

    def subset(self, keep: np.ndarray) -> "Land":
        """The land with only some of its cells, which must be whole drainage basins."""
        flows_on = self.down >= 0
        if (keep[flows_on] != keep[self.down[flows_on]]).any():
            raise ValueError("the cells to keep are not whole drainage basins")
        number = np.where(keep, np.cumsum(keep) - 1, -1)
        row0, col0 = self.rows[keep].min(), self.cols[keep].min()
        rows, cols = self.rows[keep] - row0, self.cols[keep] - col0
        down = self.down[keep]
        return Land((int(rows.max()) + 1, int(cols.max()) + 1),
                    self.transform * rasterio.Affine.translation(col0, row0),
                    rows, cols, self.fdir[keep], np.where(down >= 0, number[down], down),
                    number[self.order[keep[self.order]]], self.area[keep], self.uparea[keep])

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
    accum_src = rasterio.open(accum_path) if accum_path is not None else None
    chunks = []
    with rasterio.open(flowdir_path) as src:
        window = Window(0, 0, src.width, src.height)
        if bounds is not None:
            window = src.window(*bounds).round_offsets().round_lengths()
        for row0 in range(0, window.height, CHUNK_ROWS):
            part = Window(window.col_off, window.row_off + row0, window.width, min(CHUNK_ROWS, window.height - row0))
            codes = src.read(1, window=part)
            r, c = np.nonzero(codes != FDIR_OCEAN)
            if r.size:
                counts = accum_src.read(1, window=part)[r, c] if accum_src else np.zeros(r.size, dtype=np.int64)
                chunks.append((r + row0, c, codes[r, c], counts))
        rows, cols, fdir, accum = (np.concatenate(x) for x in zip(*chunks, strict=True))
        row0, col0 = rows.min(), cols.min()
        rows, cols = rows - row0, cols - col0
        shape = (int(rows.max()) + 1, int(cols.max()) + 1)
        transform = src.window_transform(Window(window.col_off + col0, window.row_off + row0, shape[1], shape[0]))
    if accum_src:
        accum_src.close()

    # The land cell each one flows into, -1 where flow ends, -2 where it leaves the land
    down = np.full(rows.size, -1, dtype=np.int64)
    flows = IS_D8[fdir]
    into = _find_cells(rows * shape[1] + cols, shape, rows[flows] + DROW[fdir[flows]], cols[flows] + DCOL[fdir[flows]])
    down[flows] = np.where(into >= 0, into, -2)
    n_leaving = int((down == -2).sum())
    if n_leaving:
        print(f"  WARNING: {n_leaving:,} cells flow off the land without a river mouth; treated as mouths")
        down[down == -2] = -1
    order = _flow_order(down)
    if order.size != rows.size:
        raise ValueError(f"{rows.size - order.size:,} cells flow in circles")

    area = cell_areas(transform, shape[0])[rows]
    if accum_path is not None:
        n_bad = int((accum != _accumulate(down, order, np.ones(rows.size))).sum())
        if n_bad:
            raise ValueError(f"{n_bad:,} cells of {accum_path.name} don't match the flow directions")
        print(f"  {accum_path.name} matches the flow directions in all {rows.size:,} land cells")
    return Land(shape, transform, rows, cols, fdir, down, order, area, _accumulate(down, order, area))


def own_land(land: Land, others: np.ndarray, crossing: float | None = None) -> tuple[Land, np.ndarray]:
    """
    The land that belongs to the new megabasin, and the coordinates of the other land cells.

    It is every island that none of the outlines in others touches. If crossing
    is given, it is also every drainage basin on those islands that has a cell
    at that longitude or farther east.
    """
    covered = np.zeros(land.rows.size, dtype=bool)
    tree = shapely.STRtree(others)
    for cells, rows, cols, grid_shape, transform in land.patches():
        west, north = transform * (0, 0)
        east, south = transform * grid_shape[::-1]
        near = others[tree.query(shapely.box(west, south, east, north))]
        if near.size:
            covered[cells] = rasterize([(g, 1) for g in near], out_shape=grid_shape, transform=transform,
                                       all_touched=True)[rows, cols] > 0
    island = land.connected_groups(np.ones(land.rows.size, dtype=bool))
    keep = ~(np.bincount(island, weights=covered) > 0)[island]
    if crossing is not None:
        basin_end = _label_links(land.down, land.order, np.zeros(land.rows.size, dtype=bool))[2]
        reaches_east = land.transform.c + (land.cols + 0.5) * land.transform.a >= crossing - 0.5 * land.transform.a
        crosses = (np.bincount(basin_end, weights=reaches_east, minlength=land.rows.size) > 0)[basin_end]
        print(f"  {land.area[crosses & ~keep].sum():,.1f} km² in drainage basins that reach {crossing:g}°, on islands "
              "that another megabasin covers in part")
        keep |= crosses
    print(f"  {land.area[~keep].sum():,.0f} km² left to other megabasins")
    return land.subset(keep), land.centers(np.flatnonzero(~keep))


# ── Vector part ──

def polygonize(land: Land, labels: np.ndarray) -> pd.Series:
    """One MultiPolygon for each label over 0, along the edges of the cells."""
    parts: dict[int, list] = {}
    for cells, rows, cols, grid_shape, transform in land.patches():
        grid = np.zeros(grid_shape, dtype=np.int32)
        grid[rows, cols] = labels[cells]
        for geom, value in shapes(grid, mask=grid > 0, connectivity=4, transform=transform):
            parts.setdefault(int(value), []).append(shape(geom))
    return pd.Series({k: MultiPolygon(p) for k, p in sorted(parts.items())})


def _mouth_stub(land: Land, cell: int) -> LineString:
    """A line from a river mouth cell's seaward edge to its center."""
    r, c = land.rows[cell], land.cols[cell]
    x, y = land.centers(np.array([cell]))[0]
    for dr, dc in ((0, 1), (1, 0), (0, -1), (-1, 0), (1, 1), (1, -1), (-1, -1), (-1, 1)):
        if land.find(np.array([r + dr]), np.array([c + dc]))[0] < 0:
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
    """
    COMIDs of the coastal and sink catchments, for the land cells that drain to no reach (0 elsewhere).
    """
    in_sink = land.fdir[basin_end] == FDIR_INLAND_SINK
    if (in_sink & (comids > 0)).any():
        raise ValueError("a reach ends in an inland sink, which this script doesn't handle")
    sinks, sink_number = np.unique(basin_end[in_sink], return_inverse=True)
    for cell, (x, y) in zip(sinks, land.centers(sinks), strict=True):
        print(f"  sink catchment: {land.uparea[cell]:,.2f} km² drain to the inland sink at {y:.5f}, {x:.5f}")

    rest = (comids == 0) & ~in_sink
    own_basin = rest & (land.uparea[basin_end] >= min_area_km2)
    # Each larger basin on its own, numbered from the largest down
    ends = np.unique(basin_end[own_basin])
    ends = ends[np.argsort(-land.uparea[ends], kind="stable")]
    number = np.zeros(comids.size, dtype=np.int64)
    number[ends] = np.arange(1, ends.size + 1)
    ids = np.where(own_basin, number[basin_end], 0)
    # The slopes between them, in connected groups
    group = land.connected_groups(rest & ~own_basin)
    ids = np.where(group > 0, group + ends.size, ids)
    ids = np.where(ids > 0, megabasin * 1_000_000 + 900_000 + ids, 0)
    ids[in_sink] = megabasin * 1_000_000 + 800_001 + sink_number
    return ids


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


def megabasin_outline(land: Land, others: np.ndarray) -> MultiPolygon:
    """
    The land's outline, simplified, with no holes.

    Where it borders on one of the outlines in others, it is left as it is,
    so that the border follows the unit catchments.
    """
    outline = polygonize(land, np.ones(land.rows.size, dtype=np.int32)).iloc[0]
    filled = shapely.union_all([Polygon(p.exterior) for p in outline.geoms])
    filled = shapely.get_parts(filled)
    borders = np.zeros(filled.size, dtype=bool)
    borders[shapely.STRtree(filled).query(others, predicate="intersects")[1]] = True
    simple = shapely.make_valid(shapely.simplify(MultiPolygon(list(filled[~borders])), OUTLINE_TOL,
                                                 preserve_topology=True))
    outline = shapely.union_all([simple, *filled[borders]])
    parts = [p for p in shapely.get_parts(outline) if isinstance(p, Polygon)]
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


def _area_km2(geom) -> float:
    return sum(abs(GEOD.geometry_area_perimeter(p)[0]) for p in shapely.get_parts(geom)) / 1e6


def cut_outlines(megabasins: gpd.GeoDataFrame, outline: MultiPolygon, land_left: np.ndarray
                 ) -> dict[int, MultiPolygon]:
    """
    The outlines of the other megabasins that the new outline overlaps, with it taken out of them.

    land_left holds the coordinates of their land cells, in the tiles that were read.
    """
    changed = {}
    land_left = shapely.points(land_left)
    for row in megabasins[megabasins.intersects(outline)].itertuples():
        before = shapely.get_parts(row.geometry)
        is_cut = shapely.intersects(before, outline)
        after = shapely.get_parts(shapely.difference(before[is_cut], outline))
        after = after[shapely.get_type_id(after) == shapely.GeometryType.POLYGON]
        # Leave out the slivers with no land, along the coast where the old outline was simplified
        has_land = np.zeros(after.size, dtype=bool)
        has_land[shapely.STRtree(after).query(land_left, predicate="within")[1]] = True
        after = after[has_land]
        cut = MultiPolygon([*before[~is_cut], *after])
        changed[int(row.basin)] = cut
        print(f"  took {_area_km2(row.geometry) - _area_km2(cut):,.1f} km² out of megabasin {row.basin}'s outline")
    return changed


def write_megabasins_db(src_db: Path, dst_db: Path, outlines: dict[int, MultiPolygon]) -> None:
    """Copy megabasins.db, with these outlines added or replaced."""
    shutil.copyfile(src_db, dst_db)
    with closing(sqlite3.connect(dst_db)) as conn:
        conn.enable_load_extension(True)
        conn.load_extension("mod_spatialite")
        with conn:
            for megabasin, outline in outlines.items():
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
    ap.add_argument("--crossing", type=float, metavar="LNG",
                    help="longitude where another megabasin's data ends in the middle of an island: take the "
                         "drainage basins there that reach it or lie east of it")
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
    megabasins = gpd.read_file(args.megabasins)
    megabasins = megabasins[megabasins["basin"] != nn]
    others = shapely.get_parts(megabasins.geometry.values)
    land, land_left = own_land(land, others, args.crossing)

    reaches, comids, basin_end = build_reaches(land, nn, args.threshold)
    inland = build_catchments(land, comids)
    coastal = build_catchments(land, coastal_ids(land, comids, basin_end, nn, args.min_coastal))
    check_vectors(land, reaches, inland, coastal)
    n_own = int((coastal["unitarea"] >= args.min_coastal).sum())
    print(f"[{nn}] {land.area.sum():,.0f} km² of land: {len(reaches):,} reaches and unit catchments "
          f"({inland['unitarea'].sum():,.0f} km²), {len(coastal):,} coastal catchments "
          f"({coastal['unitarea'].sum():,.0f} km², {n_own:,} of them {args.min_coastal:g} km² or more)")

    outline = megabasin_outline(land, others)
    print(f"[{nn}] outline: {len(outline.geoms)} polygons, {shapely.get_num_coordinates(outline):,} vertices")

    review = args.out_dir / f"megabasin{nn}_review.gpkg"
    review.unlink(missing_ok=True)
    reaches.to_file(review, layer="reaches")
    inland.to_file(review, layer="unit_catchments")
    coastal.to_file(review, layer="coastal_catchments")
    gpd.GeoDataFrame({"basin": [nn]}, geometry=[outline], crs=4326).to_file(review, layer="outline")

    write_basins_db(args.out_dir / f"basins{nn}.db", inland, coastal, reaches)
    write_rivers_db(args.out_dir / f"rivers{nn}.db", reaches, nn)
    write_megabasins_db(args.megabasins, args.out_dir / "megabasins.db",
                        {nn: outline, **cut_outlines(megabasins, outline, land_left)})
    print(f"[{nn}] wrote {args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
