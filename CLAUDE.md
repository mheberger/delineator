# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

`delineator` is a pip-installable Python package for fast, near-global watershed
delineation from any lat/lon point. It combines vector unit catchments (MERIT-Basins)
with raster refinement (MERIT-Hydro) so large watersheds can be delineated on a laptop.
The shippable package lives entirely under `src/delineator/`; everything else in the
repo is supporting material (data-prep scripts, tests, docs, benchmarks).

## Commands

The virtualenv is at `.venv/`. Use its tools directly (Windows layout):

```powershell
# Run the test suite
.venv\Scripts\pytest.exe

# Run a single test
.venv\Scripts\pytest.exe tests/test_core.py::test_delineate_iceland_returns_watershed

# Lint
.venv\Scripts\ruff.exe check src/ tests/

# Dependency hygiene (config in [tool.deptry] in pyproject.toml)
.venv\Scripts\python.exe -m deptry .

# Editable install after dependency/build changes
.venv\Scripts\pip.exe install -e .
```

`[tool.pytest.ini_options]` in `pyproject.toml` skips tests marked `network` by default.
Those download several GB into the default data directory; run them with
`.venv\Scripts\pytest.exe -m network`.
`[tool.ruff.lint]` selects ruff's classic default rules (`E4, E7, E9, F`) plus bugbear
(`B`) and pyupgrade (`UP`), because ruff 0.17 widened its defaults. Blind-except
(`BLE`) is left out on purpose: `delineate()` and the web app catch `Exception` to log
a warning and return `None`.

CI (`.github/workflows/tests.yml`) runs ruff and deptry (each pinned to the local
version, 0.17.6 and 0.25.1) and the default test suite on Ubuntu and Windows with
Python 3.10 and 3.14. The tests run against a regular (non-editable) install, so they
use the built wheel, as PyPI users do. They need no downloads, since the bundled Iceland
data is in the repository. Keep tests portable: build paths from `Path` parts, never
with backslashes. Close SQLite connections with `contextlib.closing`: `with conn:` only
ends a transaction.

### CLI entry points (defined in `pyproject.toml` [project.scripts], all map to `cli.py`)

```bash
delineate --point 64.71072 -21.60337                      # single point (watershed, rivers, outlets)
delineate --point 64.71072 -21.60337 --rivers false --outlets false  # watershed only
delineate --point 64.71072 -21.60337 --flowpath            # flow path to the sea, instead
delineate --point 64.71072 -21.60337 -o nordura.geojson    # name the file; extension sets the format
delineate --csv outlets.csv --output-format geojson        # batch (needs id,lat,lon cols)
delineator_download --basin 62                             # pre-download a megabasin
delineator_dir                                            # print the data directory
delineator_serve                                          # local Flask app at :5000
```

The command names don't all match their function targets: `delineate → cli.main` and
`delineator_serve → cli.serve_cli` (the other two match their command names).

Output names follow one rule: a name the user chose (`-o`, `--id`, a CSV's ids) is
replaced on the next run; the name `delineate` chose (`watershed.gpkg` for a bare
`--point`) never is: `cli._delineate_dataframe` passes `overwrite=False`, and
`write_outputs` numbers the files instead (`watershed_2.gpkg`). Replacing a watershed
replaces the whole set: with one file per layer, its old `rivers` and `outlets` files are
deleted if they aren't written again. `flowpath_<id>` is from another run, so it stays.

## Data model — critical to understand before changing anything

The globe is split into **65 megabasins** (integer IDs 11–86; Greenland/91 excluded),
listed in `constants.VALID_MEGABASINS`. Each megabasin needs four data files:
`basins{NN}.db`, `rivers{NN}.db` (SQLite/SpatiaLite vector), and `flowdir{NN}.tif`,
`accum{NN}.tif` (rasters).

- **Only megabasin 27 (Iceland) is bundled** in `src/delineator/data/`. All other
  regions download on first use via `pooch`, verified against SHA-256 hashes in
  `constants.HASHES`. Tests rely on the bundled Iceland data (coordinates ~64.7, -21.6).
  The bundled data files (about 147 MB) are committed to git, so the wheel includes them;
  `[tool.hatch.build] artifacts = ["src/delineator/data/**"]` in `pyproject.toml` keeps
  them in it even if a .gitignore pattern ever matches them. Don't remove it.
  The data files are CC BY-NC-SA 4.0 (derived from MERIT Hydro and MERIT-Basins),
  not MIT, which is why `pyproject.toml` declares `license = "MIT AND CC-BY-NC-SA-4.0"`
  and lists `LICENSE-DATA` in `license-files`.
- Inside each `basins{NN}.db`: `l0_basins` is the raw MERIT unit catchments (a `nextdown`
  column encodes the drainage graph); `l1`–`l4` are pre-aggregated nested catchments at
  coarser sizes ("Hierarchical Spatial Aggregation"). Upstream traversal is a recursive
  SQL CTE over `l0_basins.nextdown` (see `queries.get_upstream_comids`). The aggregation
  levels let the code dissolve a handful of large polygons instead of thousands of small
  ones at runtime.
- When `constants.HASHES` changes because data files were regenerated, bump
  `constants.DATA_DIR_NAME` (e.g. `"v4"` → `"v5"`). Default-managed data lives in a
  version-named subfolder so corrected files land in a fresh directory; user-supplied
  data dirs (CLI `--data-dir`, `DELINEATOR_DATA_DIR`, or `DelineatorConfig(data_dir=...)`)
  use a flat layout. See `settings.DelineatorConfig._resolve_data_dir`.
- Files download from Source Cooperative, product `mghydro/delineator`
  (`download.DATA_URLS`, tried in order; `https://data.source.coop/mghydro/delineator/`).
  It is one flat folder with no version subfolder, uploaded with
  `data_mgmt/upload_to_source_coop.py`. Uploading new data there replaces the files
  older releases download: their hash checks fail, and `download._download_file` tells
  the user to upgrade (also on a 404 or 410 from every host). mghydro.com still serves
  the v3 files to releases ≤ 2.2.7, from its flat `/watersheds/data/` folder.
- Since v4, `l0_basins` has a covering index on `(nextdown, comid)`, so the upstream CTE
  never reads table rows (`data_mgmt/3_rivers/create_merit_sqlite_indexes.py`).
- Since v4, `l0_basins` also holds MERIT-Basins' **coastal unit catchments** (COMIDs with
  9 as the third digit, `queries._is_coastal_catchment`; 67,901 in all, none in 49). They
  have `nextdown` 0, no river reach, no upstream catchments, and no place in
  `catchment_hierarchy`/L1–L4. No cell in them drains 25 km², so `_split_catchment(...,
  no_reach=True)` snaps to the cell with the most drainage within `search_dist` when no
  stream cell is in reach. `megabasins.db`'s outlines were extended to cover them
  (`data_mgmt/4_megabasins/extend_megabasins_with_coastal.py`), and the raster masks
  include them.
- Since v4, `l0_basins` also holds **sink catchments** (COMIDs with 8 as the third digit,
  `queries._is_sink_catchment`), filling the gaps MERIT-Basins leaves at inland sinks.
  Where two or more reaches end in one sink (cell 255), MERIT-Basins has no catchment for
  the sink cell and the slopes draining straight into it; a few small closed basins with no
  reach at all are gaps too. Each sink catchment has `nextdown` 0, and the catchments of the
  reaches ending in its sink were re-pointed at it (their `nextdown` was 0), so it is the
  outlet of the whole endorheic basin. It has no river reach, no rivers DB record, and no
  place in `catchment_hierarchy`/L1–L4 (it is never upstream of anything). Its only cell
  draining ≥ 25 km² is the sink, so snapping lands there; `get_rivers` counts stream orders
  from the largest inflowing reach, `get_upstream_area` sums the inflows' `uparea`, and
  `trace_downstream` ends at the sink. One with no inflow gets `_split_catchment(...,
  no_reach=True)`, like a coastal one. Built by `data_mgmt/2_catchments/find_catchment_gaps.py`
  (review GeoPackage) and `append_sink_catchments.py` (4,899 in 42 megabasins, 16 of them
  closed basins; 10,065 catchments re-pointed; `--revert` undoes it). They lie inside the
  megabasin outlines, so the raster masks already cover them. The one exception was a gap
  in Jamaica (76800003) that the old outline had a hole over; megabasin 76's rasters were
  re-masked with the hand-edited outline and its sink catchments rebuilt (see the script's notes).
- The bundled `megabasins.db` was then edited by hand (December 2026): no holes, almost
  no overlap between neighbours (2.2 km² in all, 2.0 of it between 15 and 17), and no piece
  of megabasin 15 in the Mali enclave that basins14.db covers. Re-running the script above doesn't reproduce it. It was saved
  through GDAL, so its geometry column is `GEOMETRY` and its index
  `idx_megabasins_GEOMETRY`; `spatial._get_rtree_table` matches index names without case.
- Since v4, the rasters are blank outside their megabasin and stored as 256×256 tiles
  (flowdir ZSTD, accum lossless LERC_ZSTD). The tiles make the small windowed reads in
  `merit_detailed` about 10× faster than the old one-row strips. They're built by
  `data_mgmt/0_raster/merge_rasters.py` (5° tiles to one file per megabasin, from the
  list in `basins_tiles.csv`) and then `mask_rasters.py`; its README has the benchmarks.
- **Megabasin 35 continues past the 180° meridian** (`constants.MEGABASINS_PAST_180`):
  its outline, catchments and rivers have longitudes up to 191.0 there (169.0° W, 2,638
  unit catchments). The public functions take longitudes in (-180, 180).
  `spatial._data_longitude` converts a point to the data's longitude once the megabasin is
  known, everything inside works in those, and `spatial._from_data_longitudes` moves the
  results back, whole: a watershed that crosses 180° is never split, and runs past ±180
  (except in KML files, where `util._cut_at_180` cuts it).
  `building_blocks` geometries keep the data's longitudes, so that pieces fit together.
- **Since v5, the rasters cover every unit catchment** in all of MERIT-Basins' megabasins (checked for
  each of the 1,502 pairs of a megabasin and a 5° tile that its catchments reach into).
  In v4, `basins_tiles.csv` had left out 32 tiles in 12 megabasins, nearly all small
  islands, and megabasin 35's rasters ended at 180° and 50° N. Only those 13 megabasins'
  rasters differ between v4 and v5 (18, 25, 28, 29, 35, 41, 52-56, 66, 72). If unit
  catchments are ever added, check the tile list again.
- Users may still have v4 rasters in their own data folder, so the code doesn't assume
  full coverage. `merit_detailed` raises `_NoRasterData` if the rasters don't cover the
  outlet, are blank there, or if some of what drains to it may be past their edge, and
  `core` falls back to low-res with a warning. pysheds leaves the outermost row and column
  of its grid out of every catchment, so the edge check looks at two.
- **Megabasin 58, Hawaii, isn't from MERIT-Basins**, which has no data there. Since v5,
  `data_mgmt/2_catchments/build_megabasin.py` derives its reaches and unit catchments from
  the MERIT Hydro rasters, with MERIT-Basins' conventions (checked on Iceland). Its coastal
  catchments differ on purpose: each coastal basin of 1 km² or more is one of its own,
  because a coastal outlet snaps to the cell that drains the most in its polygon.
- **So are megabasins 19, 39, 59 and 69**: the islands far out in the Indian, Arctic,
  Pacific and Atlantic Oceans. They hold every island group that no other megabasin
  covers and that has an island of 1 km² or more. Left out are about 9,000 islets, the
  largest 2.7 km², nearly all within 30 km of another megabasin; Niue isn't in MERIT Hydro.
  Their rasters span whole oceans (up to 10 billion pixels) but are at most 2.4 MB, because
  tiles with only nodata aren't stored (`SPARSE_OK`). 59 has longitudes from 176.9° to
  254.6° (it is in `MEGABASINS_PAST_180`). Megabasin 39 has two reaches and no L1-L4.
  59 has one sink catchment (59800001, the crater of Tofua in Tonga).
- **In Fiji, 59 borders on 55**, whose data end at 180°. The drainage basins with land east
  of 180° are in 59, whole, and were cut out of 55's outline (35.5 km²), so that no
  watershed stops at the meridian. That left seven one-cell holes in 55's outline, which 59
  fills, where such a basin's stream flows from corner to corner. `basins55.db` was not changed: three of its coastal
  catchments (55900497, 55900507, 55900518) still hold the western part of basins that
  are now in 59. An outlet in the rest of those three can snap to such a stream, and its
  watershed is then cut at 180°, as it always was.
- v5 also corrects the areas in megabasin 35 (`area_km2` in `basins35.db`, `uparea` in
  `rivers35.db`) for what crosses or lies downstream of 180°. The two files belong
  together: high-res mode subtracts one from the other. See `data_mgmt/README.md`, step 5.
- The runtime never loads the SpatiaLite extension (removed July 2026 after benchmarks
  showed no advantage once the DBs had attribute indexes). The `.db` files are still
  SpatiaLite-format — `data_mgmt/` uses SpatiaLite to build them, and `spatial.py`
  reads their R*Tree index tables (`idx_{table}_{geom}`) as plain SQLite virtual tables.

## Runtime architecture (`src/delineator/`)

`delineate(lat, lng, config)` in `core.py` is the pipeline entry point. It returns a
3-tuple of GeoDataFrames `(watershed, rivers, outlets)`, any of which may be `None`.
It **logs warnings and returns `None` on failure rather than raising** — preserve this.
`delineate` and `trace_downstream` find the megabasin and catch every exception; the
rest is in `_delineate_in_megabasin` and `_trace_downstream_in_megabasin`, which let
exceptions through.

Pipeline steps in `core.delineate`:
1. Validate coords (`util._validate_outlet_coordinates`).
2. Point-in-polygon to find the megabasin, then the home unit catchment
   (`spatial._point_in_polygon_analysis`, with `search_dist` fallback for near-misses).
3. Recursive-CTE query for all upstream comids (`queries.get_upstream_comids`), and —
   for multi-catchment watersheds — the hierarchical grouping query
   (`queries.get_hierarchical_basins`), both while the scoped basins
   DB connection is open.
4. **High-res only** (`config.high_res`, on by default): split the home catchment at
   the outlet using raster methods (`merit_detailed._split_catchment`, backed by
   `pysheds` + the flowdir/accum rasters). This is also where pour-point **snapping**
   happens, gated by `config.stream_threshold_km2` (used as given; if no cell in the
   home catchment exceeds it, snapping fails with a warning). Then
   `merit_detailed._is_on_mainstem` decides whether the upstream catchments drain to the
   outlet. Where any do (`has_inflow`), it's a connectivity test, never an area test:
   the outlet cell's accumulation (upstream pixel count) minus the split's cell count is
   the inflow from outside the home catchment, 0 for an outlet off the reach and at
   least 25 km² on it; the cut is at 12.5 km². If no inflow reaches the outlet, the
   watershed is just the split. 3.0.0 compared drainage areas with
   `constants.MERIT_REACH_THRESHOLD_KM2` (25 km²) instead, and skipped the check for
   snap thresholds ≥ 25 km². Near the equator its pixel areas were 0.67% too big, so
   off-reach tributaries draining 24.83–25 km² got the upstream catchments attached
   across dry land (Borneo, COMID 52015817). Don't reintroduce an area test there. In a
   headwater catchment (no inflow) the area test only sets `on_mainstem` for
   `building_blocks.split_catchment`, which upstream-delineator uses to cut reaches.
5. Fetch upstream geometries by aggregation level and `unary_union` them
   (`queries.get_upstream_geometries`), splicing in the split home catchment.
6. Optional hole-filling (`util._close_holes`), simplify, `clean` (buffer/unbuffer),
   smooth and round. Then the holes are filled again: a gap can be open to the outside
   through a slit of no width, which `clean` and rounding each close, making it a hole
   (e.g. 64.595, -18.65583). The areas are computed after that, from the polygon before
   simplifying plus what the second fill added.
7. Optional rivers (`queries.get_rivers`) and outlet points.

`trace_downstream(lat, lng, config)` in `core.py` is the second entry point. It
returns one GeoDataFrame (or `None`, same no-raise rule) of the flow path from a point
to the river mouth or inland sink, one row per segment, lines drawn in flow order.
In high-res mode it first walks the D8 flowdir raster from the point
(`merit_detailed._trace_flow_path`, windowed reads) until a cell center is on the
reach of its unit catchment (`core._CatchmentReaches` looks up the catchment and its
reach once, and reuses them while the walk stays inside); then it follows
`rivers.nextdownid` with a recursive CTE
(`queries.get_downstream_reaches`). `rivers.comid` is the table's `INTEGER PRIMARY KEY`,
so the downstream walk needs no extra index. As on the Global Watersheds web app, a
flow path is an alternative to a watershed, never added to one: `delineate --flowpath`
writes only the flow path (`flowpath_<id>.gpkg`), and the web app does one task per
click, `/delineate` or `/flowpath`. Both trace from the point itself. Data facts it
relies on: river lines are
stored downstream end first; the rasters' origin is offset half a pixel
(e.g. −25.000417, 74.999583), so reach vertices sit on raster cell centers and
catchment polygon edges on pixel edges; from a coastal unit catchment the raster walk
reaches the sea before any reach, so the path is the raster segment alone. A pixel
count times one pixel's area is only right for a small area: for a whole basin, whose
pixels shrink toward the poles, it was up to 37% off (3.0.0). So the raster segment's
`uparea` is the reach's `uparea` less `merit_detailed._drainage_between` the join and
`_CatchmentReaches.reach_outlet()`. A reach's `uparea` belongs to its first stored
vertex *inside its own unit catchment*, which is usually the second one: the first is
the confluence cell in the next catchment.

Module map:
- `core.py` — orchestration (`delineate`, `trace_downstream`, `downloader`).
- `settings.py` — `DelineatorConfig` dataclass: the single source of truth for all
  options + validation + env-var resolution (`DELINEATOR_DATA_DIR`,
  `DELINEATOR_OUTPUT_DIR`, `DELINEATOR_AUTO_DOWNLOAD`). Config objects are mutable and
  reused across calls; `core.delineate` does not mutate them (the web app in `serve.py`
  still copies per request before applying client option overrides).
- `queries.py` — all SQL against the basin/river DBs.
- `spatial.py` — point-in-polygon lookups.
- `merit_detailed.py` — the only raster/pysheds code; runs on a single catchment for speed.
  Also the downstream flow-path walk (`_trace_flow_path`), which uses rasterio directly.
- `smoothing.py` — optional output beautification (`config.smooth`): Catmull-Rom splines for
  rivers, Chaikin corner cutting for the watershed boundary. Runs last, after simplify/clean.
- `data.py` / `download.py` — locating and fetching data files (pooch, hashes, stale-data warnings).
  pooch draws its progress through `download._DownloadProgress`, which also records each
  running download in module-level state. The web app's `/progress` route serves that
  record, and the page polls it while a click waits, so a first click in a region shows
  its downloads in the status bar. `download.py` knows nothing of Flask.
- `constants.py` — megabasin IDs, pixel geometry, `HASHES`, `DATA_DIR_NAME`.
- `util.py` — `write_outputs` and geometry helpers. `validation.py` — CSV normalization.
- `building_blocks.py` — the pipeline steps as **provisional** public functions
  (`find_unit_catchment`, `upstream_catchments`, `unit_catchments`, `river_reaches`,
  `split_catchment`, `polygon_area_km2`, `close_holes`): thin wrappers over the private
  helpers above, for upstream-delineator and similar programs. They may change in a
  minor release (note it in the CHANGELOG); keep their signatures free of connections,
  table names and shapely `(lng, lat)` points, so the internals can change behind them.
  Unlike `delineate()`, they raise (`ValueError`, `FileNotFoundError`) and return `None`
  only for a result that doesn't exist.
- `cli.py` — Click commands. `serve.py` — Flask web app.
- `__init__.py`'s `__version__`, and the `version` in the README's BibTeX citation, must
  be kept in sync with the version in `pyproject.toml`.

## `data_mgmt/` — offline data-prep pipeline (NOT shipped)

Numbered folders (`0_raster` → `6_illustrate`) reproduce the source `.db`/`.tif` files
from raw MERIT-Basins/MERIT-Hydro downloads: fix shapefile geometries, build the
SpatiaLite basin DBs with nested aggregation (`aggregate_basins.py` + `consolidate.py`),
build river DBs, compute SHA-256 hashes for `constants.HASHES`. Several scripts run
inside QGIS's Python (filenames prefixed `qgis_`). This code is excluded from deptry
(`extend_exclude`) and never imports as part of the package. Regenerating data here is
what forces a `DATA_DIR_NAME` bump and a new `HASHES` block.

## Conventions

- Coordinate order is **(lat, lng)** in the public `delineate()` API, but shapely
  `Point`s are constructed `(lng, lat)`. Watch this at every boundary.
- All geodata is EPSG:4326. River lengths are geodesic (`pyproj.Geod`). Polygon areas
  (`util._get_polygon_area`) come from a Lambert azimuthal equal-area projection on
  WGS84, centered on the polygon; on MERIT's short pixel edges they match
  `Geod.geometry_area_perimeter` and are a little faster for real watersheds.
- The accumulation rasters count upstream pixels (the cell included); `util.pixel_area`
  turns a count into km² with the cell's area on the WGS84 ellipsoid. That matches
  MERIT-Basins' `uparea` to within 0.01% (median, checked at 3°, 40° and 65°). The
  geocentric-radius formula it replaced was +0.67% off at the equator, −1% at 65°.
- Private helpers are underscore-prefixed and imported across modules by name.
