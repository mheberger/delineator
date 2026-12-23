# Changelog

All notable changes to this project are documented here.

Format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).


## [3.1.0] - 2026-12-22

### Added

- `delineator.building_blocks`, the steps of `delineate()` as separate public
  functions, for programs that need the pieces rather than one dissolved
  watershed: `find_unit_catchment()`, `upstream_catchments()`,
  `unit_catchments()`, `river_reaches()`, `split_catchment()` (which returns
  a `SplitCatchment`), `polygon_area_km2()` and `close_holes()`. They are
  provisional: they may change in a minor release, with a note here. Unlike
  `delineate()`, they raise `ValueError` on bad input and
  `FileNotFoundError` for missing data files. The split home catchment plus
  the unit catchments upstream of it make the watershed `delineate()`
  returns, to within 0.01 km² on the test outlet's 493 km².
- Hawaii, as megabasin 58. MERIT-Basins has no data for it, but MERIT Hydro
  does, so its 264 river reaches and 1,603 unit catchments were derived from
  MERIT Hydro's flow directions, with the conventions of MERIT-Basins. The same
  method finds all 1,973 of MERIT-Basins' reaches in Iceland. Hawaii's four data
  files (25 MB) download on first use, as for other regions. Most of its
  streams drain less than 25 km², so for those, set a lower
  `stream_threshold_km2`.
- Four more megabasins, made in the same way, for the other islands that MERIT
  Hydro covers and MERIT-Basins doesn't: 19 in the Indian Ocean (Réunion,
  Mauritius, Seychelles, Kerguelen...), 39 in the Arctic, 59 in the Pacific
  (Samoa, Tonga, Tahiti, Easter Island...) and 69 in the Atlantic (Azores, Cape
  Verde, Bermuda, South Georgia...). They have 36,900 km² of land, 275 river
  reaches and 9,204 unit catchments, in 16 files (90 MB). Megabasin 59
  also has the parts of Fiji east of 180°, and the drainage basins there that
  cross it, which megabasin 55 cut off at the meridian.

### Fixed

- Near the equator, `delineate()` could give an outlet on a small tributary
  the unit catchments upstream of its own, which drain to the main river and
  not to the tributary. The watershed came back in pieces, far too large. In
  Borneo, at -0.10200, 112.09767 (unit catchment 52015817), 3.0.0 returned a
  465.4 km² MultiPolygon with a 4 km gap, where the tributary drains 24.9 km².
  It had two causes:
  - `util.pixel_area` measured pixels with the geocentric radius, which made
    them 0.67% too large at the equator (and 0.8% too small at 60°). Cells on
    streams draining 24.83–25 km² then appeared to drain the 25 km² where
    MERIT-Basins starts a river reach. Pixels are now measured on the WGS84
    ellipsoid, as MERIT Hydro measures them: pixel counts times these areas
    match the rivers' `uparea` to within 0.01% (median) at 3°, 40° and 65°.
    This moves snapping slightly everywhere: a stream threshold of 25 km² is
    now 0.67% more pixels at the equator, and up to 1.1% fewer at 70°. From
    the Borneo point, the default settings now snap onto the main river,
    0.35 km away, and return its 629.5 km² watershed, in one piece.
  - Whether the unit catchments upstream drain to the outlet was decided by
    comparing its drainage area with 25 km², and with the default stream
    threshold of 25 km² it wasn't checked at all. It is now decided by
    whether their flow reaches the outlet: the outlet's upstream pixel count
    from the accumulation raster, less the cells of the split home catchment
    that drain to it, is the flow from outside the home catchment. That is 0
    for an outlet off the reach and at least 25 km² on it. The test no
    longer depends on pixel areas, and costs one count. With a 5 km²
    threshold, the Borneo point returns the tributary's 24.8 km².
    `building_blocks.split_catchment()` uses the same test for
    `on_mainstem`. In a headwater unit catchment, which nothing drains into,
    `on_mainstem` still compares the drainage area with 25 km²; there it
    doesn't change the watershed.

  About 0.35% of the unit catchments with inflow in tropical megabasins hold
  such a tributary. At 124 of them, in seven megabasins, 3.0.0 returned
  watersheds 3 to 74 times the area that drains to the outlet (31 of them in
  pieces); delineator now matches it to within 0.2%, with the default
  settings and with snapping off. In 9 of those, a point snapped with the
  corrected pixel areas still landed on a stream draining just over 25 km²
  that no reach follows; the new test caught them all. On 660 random outlets
  in 11 megabasins from 12° S to 72° N, the only watershed that changed was
  one that 3.0.0 got wrong the same way. Off the reach, the flow from
  outside the home catchment was exactly 0 pixels every time; on it, at
  least 53 km².
- `trace_downstream()` ended its raster walk at the first cell it computed
  to drain 25 km². Near the equator, that could be a cell on a tributary that
  no reach follows, and the path then jumped across land to the nearest point
  on the reach. The walk now ends at the first cell on the reach of its unit
  catchment: MERIT-Basins draws each reach through the centers of the cells
  it crosses.
- `trace_downstream()` gave the wrong `uparea` for the raster segment where it
  joins a large river: the number of pixels upstream times the area of one
  pixel at the join. A pixel's area depends on its latitude, so for a basin
  that spans many latitudes this was far off: 37% too small beside the lower
  Yenisei, 26% beside the lower Ob, and 16% too large beside the lower
  Mississippi. It now comes from the river database: the reach's `uparea`,
  less what joins the reach below that point. In an inland sink, it is the
  sum for the reaches that end there. The `reach` rows were right.
- In a coastal unit catchment, `delineate()` could return a watershed of 0.0 km²,
  as at 66.11917, -17.0125 in Iceland. In MERIT-Basins, some coastal unit
  catchments overlap the mouth of the river next to them by a cell or two. The
  outlet snapped to that cell, which drains the whole river, but none of the
  river's basin is in the coastal catchment, so the watershed was only the cell
  itself. Snapping in a coastal unit catchment, or in a small closed basin that no
  river flows into, now counts only the drainage from inside it. From that point,
  the outlet now snaps to the largest coastal stream within 5 km, and its watershed
  is 8.2 km². This affected 2,962 coastal unit catchments (4.4% of them), in 50
  megabasins, at points within `search_dist` of the river mouth. A point on the
  river mouth itself gets the river's watershed, as before.
- With `fill=True`, a watershed could come back with a one-pixel hole, at
  about 1 outlet in 200. The gap was open to the outside through a slit of no
  width, so it wasn't a hole when the holes were filled, and cleaning or
  rounding then closed the slit. Holes are now filled again at the end, and
  what that adds is counted in `area_km2` and `filled_area`.
- Filling a hole that had another part of the watershed inside it left that
  part there, overlapping the filled hole. With `clean=False` the polygon
  was then invalid, and `area_km2` counted the part twice. This was found
  with a made-up shape, not a real watershed.
- `delineate()` and `trace_downstream()` raised an exception if a data file
  was damaged, though they are documented to log a warning and return `None`.
  It also ended a `delineate --csv` run at that outlet. They now catch any
  error, and the warning names the files to check. The traceback is logged at
  the DEBUG level.
- `write_outputs()` accepted an `id` or a `name` that can't be in a file name.
  On Windows, `id="USGS:01646500"` returned a path as if it had worked, but
  left only an empty file named `watershed_USGS`. Any of `< > : " / \ | ? *` is
  now a `ValueError`, on every platform, as it already was for `--id` and
  the ids in a CSV. `delineate -o` rejects them too, before delineating.
- In formats with one file per layer (GeoJSON, shapefile, KML, Parquet),
  replacing a watershed left the old `rivers` and `outlets` files beside the
  new one if it was written without them. They are now deleted, so the files
  of one name always go together, as the layers of a GeoPackage do. Only the
  files of the watershed being replaced are deleted, and never a flow path
  with the same id.
- Easternmost Russia, from 180° to 169° W, could not be reached: points there
  were "not in any megabasin". The data for megabasin 35 has always covered
  it, with longitudes of 180 to 191. `delineate()`, `trace_downstream()` and
  `building_blocks` now find those points, and results are given in the usual
  longitudes. A watershed or flow path that crosses the 180° meridian stays
  in one piece, on the side of the point you gave, so its longitudes can run
  a little past 180 or -180. KML allows no such longitudes, so in a KML file
  it is cut at the meridian; GDAL used to stretch it around the globe.
- The web app draws a watershed or flow path where you clicked, also after
  panning across the 180° meridian, for example east from Russia to Chukotka.
  It drew them on the usual copy of the world, 360° away, and the map flew
  there.
- Data version v5: the rasters now cover every unit catchment. Those for
  megabasin 35 ended at 180° and at 50° N, and were blank over a few islands,
  among them Wrangel Island. In 12 other megabasins (18, 25, 28, 29, 41, 52, 53,
  54, 55, 56, 66 and 72), 32 of the 5° MERIT Hydro tiles had been left out. What
  they hold is about 200 unit catchments, nearly all on small islands, such as
  Sable Island, Tuvalu and many of the Marshall Islands. High-res mode failed in
  these places, or cut the watershed or flow path off at the edge without saying
  so. In all other unit catchments, the rasters have the same values as before.
- Data version v5 corrects areas in megabasin 35. For unit catchments that cross
  the 180° meridian, `area_km2` in `basins35.db` was up to hundreds of thousands
  of km² too large. So was `uparea` in `rivers35.db` for the 306 river reaches at
  and below the meridian, and with it the `uparea` of rivers and flow paths there.
- Data version v5 completes the watersheds of four inland sinks, in megabasins 46,
  47 and 66. Three small rivers, each draining 25.1 km², were not joined to the sink
  they end in, because the script that found the sinks used the old pixel areas (see
  above). At a sink in the Atacama (-24.2275, -67.6458), the two rivers that end
  there were not joined at all: its watershed was 6,614 km² and is now 6,834 km².
  That sink's unit catchment is new, 66800055, and the ones that had that number and
  up in megabasin 66 have moved up by one.
- The default data folder is now `v5`, so delineator downloads each megabasin's
  data files again on first use, the unchanged ones included. If you keep the
  data in your own folder (`--data-dir`, `DELINEATOR_DATA_DIR`), the v4 files
  there still work. To get the corrections, download the rasters of the 13
  megabasins above again, `basins46.db`, `basins47.db` and `basins66.db`, and for
  megabasin 35 all four files: its two databases and its rasters belong together.
- Where the rasters don't cover what they are needed for, as with v4 files in the
  places above, `delineate()` and `trace_downstream()` now log a warning and give
  the low-res result.


## [3.0.0] - 2026-12-12

### Added

- `trace_downstream(lat, lng, config)` traces the flow path from a point down
  to the river mouth or inland sink, and returns it as a GeoDataFrame of
  LineStrings in flow order. In high-res mode, the path starts at the point
  itself and follows the flow direction raster until it meets a river reach,
  then follows the MERIT-Basins reaches. Each row has the segment's length,
  the distance from the start, the drainage area and the stream order. The
  path from near Cusco to the mouth of the Amazon (6,100 km, 707 reaches)
  took 0.24 s on a laptop, with the river database already in the file
  cache. It needs no new index: each step down the river network looks up
  `rivers.comid`, the table's primary key.
- `delineate --flowpath` traces the flow path from each point instead of
  delineating its watershed, and writes it to `flowpath_<id>.gpkg` (layer
  `flowpath`) or a `flowpath_<id>` file in other formats. `write_outputs()`
  takes a flow path as a new `flowpath_gdf` argument, and its
  `watershed_gdf` argument is now optional.
- The web app can trace flow paths. As on Global Watersheds, a selector at
  the top of the page sets what a click does: delineate the watershed
  upstream of the point, or trace the flow path downstream from it (keys
  U/W and D/F). The flow path starts at the point clicked. The info panel
  gives its length and number of river reaches, and a button downloads it
  as GeoJSON. Options that apply only to watersheds are greyed out.
  So are options that need another one turned on, such as Stream orders
  while Return rivers is off, or Stream threshold in low-res mode. The new
  `/flowpath` endpoint takes the same request body as `/delineate` and
  returns `{"flowpath": ...}`.
- The web app shows data downloads on the page. The first click in a region
  downloads its data files, which can take minutes; the status bar now names
  each file as it downloads, with the MB received and the percentage, where
  before only the server's console showed it. While a click waits, the page
  polls a new `/progress` endpoint once a second; those requests are left
  out of the server's request log.
- `delineate -o FILE` (or `--output`) names the output file for a single
  `--point`, folder included, and its extension sets the format:
  `-o D:/watersheds/olfusa.geojson`. With one file per layer, the other
  layers go beside it, as in `olfusa_rivers.geojson`. A file of that name is
  replaced. Before, `--output-dir` set the folder and `--output-format` the
  extension, but the name was always `watershed`, with any `--id` after it.
- `write_outputs()` takes `name=`, the file name to write in place of
  `watershed`, `rivers` and the rest, and `overwrite=`, which when False
  leaves existing files alone and numbers the new ones instead. It returns
  the paths of the files it wrote.

### Changed

- `delineate --point` with no `-o` or `--id` no longer replaces an earlier
  output. If `watershed.gpkg` is already there, it writes
  `watershed_2.gpkg`, then `watershed_3.gpkg`, and so on. Before, every run
  wrote `watershed.gpkg`, replacing the last one, or failing on Windows while
  it was open in QGIS. Names you choose, with `-o`, `--id` or a CSV's ids, are
  still replaced.
- The web app rounds a clicked point to 4 decimal places (about 11 m, well
  under the data's 90 m pixels) before sending it, as its pointer readout
  shows it. It sent the map's full precision, as in 64.710718273.
- `delineate` now lists each file as it writes it. The closing "Done. Output
  written to output/" line is gone for `--point`; for `--csv` it now says how
  many of the outlets were written.

- The `delineate` command now writes rivers and outlet points by default, so a
  GeoPackage holds the watershed, rivers and outlets layers. Use
  `--rivers false` and `--outlets false` to leave them out. A bare `--rivers`
  or `--outlets` still works and means `true`.
- The `delineate` command now fills small holes in the watershed by default,
  matching `DelineatorConfig(fill=True)`, so the command line and Python use
  the same defaults. Use `--fill false` to keep the holes. A bare `--fill`
  still works and means `true`.
- `stream_threshold_km2` is now used exactly as given. Before, it was silently
  capped at 25% of the outlet's unit catchment area
  (`ADAPTIVE_THRESHOLD_FRACTION`), so in small catchments the outlet could
  snap to a channel much smaller than the threshold asked for. Removed the
  `ADAPTIVE_THRESHOLD_FRACTION` constant. If no cell in the unit catchment
  drains more than the threshold, snapping now fails with a warning that
  gives the catchment's largest drainage area. At the default of 25 km² (the
  MERIT-Basins reach threshold) this should not happen; above it, small
  headwater outlets may need a lower threshold.
- Data version v4: the basin databases (`basins{NN}.db`) have an index on
  `l0_basins(nextdown, comid)` in place of the one on `nextdown` alone.
  Tracing a watershed upstream now reads only that index, not one table page
  per unit catchment. For the Amazon at its mouth, that query reads 9 MB
  instead of 850 MB, and from a cold file cache it takes 1.4 s instead of
  14.5 s. The default data folder is now `v4`, so delineator downloads each
  megabasin's data files again on first use, the unchanged rivers databases
  included. If you keep the data in your own folder (`--data-dir`,
  `DELINEATOR_DATA_DIR`), the v3 files there still work, without the
  speed-up or the coastal catchments; download the new ones to get them.
- Data version v4 adds MERIT-Basins' coastal unit catchments to the basin
  databases: the strips of coast, and the small islands, that drain straight
  to the sea along streams smaller than 25 km². There are 67,901 of them, 356
  in Iceland, and none in megabasin 49. Their COMIDs have a 9 as the third
  digit, e.g. 27900014; they have no river reach, and nothing drains into
  them. Before, a point on such a coast was in no unit catchment, so
  `delineate()` used the nearest river catchment within `search_dist`, or
  failed. The v4 rasters cover the coastal catchments, and the megabasin
  outlines in the bundled `megabasins.db` now include them, so points on
  islands far from the mainland, such as Jan Mayen, are found. The outlines
  also have no more holes, so a point in a lagoon or an inlet is found in its
  megabasin too, and neighbouring outlines barely overlap (about 2 km² in
  all).
- Data version v4 adds 4,898 sink unit catchments, in 42 megabasins, to fill
  the gaps MERIT-Basins leaves at inland sinks. Where two or more rivers end
  in the same sink, such as a dry lake in the Great Basin, MERIT-Basins has
  no unit catchment for the sink itself and the slopes that drain straight
  into it, and 16 small closed basins with no river at all are missing too.
  Their COMIDs have an 8 as the third digit. The unit catchments of the
  rivers that end in the sink now drain into it, so an outlet in it snaps to
  the sink and its watershed includes every river that ends there; its
  upstream area is the sum of theirs, and a flow path ends there. Before, a
  point in one of these gaps was in no unit catchment, so `delineate()` used
  the nearest river catchment within `search_dist`, or failed. The bundled
  Iceland data has none.
- Data version v4: the flow direction and accumulation rasters are blank
  outside their megabasin and its unit catchments, and are stored as
  256 × 256 tiles (flow direction ZSTD, accumulation lossless LERC_ZSTD). They
  total 19.7 GB instead of 42.3 GB, and the small windowed reads during a
  delineation are about 10 times faster. The results are the same.
- In a coastal unit catchment, if no stream cell within `search_dist` drains
  `stream_threshold_km2`, which at the default of 25 km² is always the case,
  the outlet snaps to the cell with the largest drainage area within
  `search_dist` instead, and a warning says so. Its watershed has an
  `area_km2`, and never any rivers.
- Data files now download from Source Cooperative,
  `https://data.source.coop/mghydro/delineator/`, instead of mghydro.com. You
  can also browse and download them at
  https://source.coop/mghydro/delineator. If the
  server no longer has this release's copy of a file (it is missing, or its
  hash doesn't match), the warning now says to upgrade delineator.
- A custom data directory (`data_dir` or `DELINEATOR_DATA_DIR`) that has its
  own copies of Iceland's data files (megabasin 27) now uses them, as it
  would for any other megabasin. Before, any data file whose name contained
  "27" always came from the package. The bundled copy is still used when the
  directory doesn't have the file, and always in the default data directory.
- `delineator.queries.get_hiearchical_basins` is now spelled
  `get_hierarchical_basins`.

### Fixed

- In low-res mode (`high_res=False`), `delineate()` returned None for any unit
  catchment that nothing drains into, such as a headwater catchment. It now
  returns the whole unit catchment.
- A point in a 64 km² area of Mali, around 16.48° N, 8.21° W, was looked up
  in megabasin 15, which has no unit catchments there, so `delineate()`
  failed with "The requested outlet is not in any unit catchment". The
  bundled `megabasins.db` now puts it in megabasin 14.
- delineator now finds a database's R*Tree spatial index whatever the case
  of its geometry column's name. Files saved from QGIS or GDAL name it
  `GEOMETRY`, and for those delineator read the whole table on every lookup
  instead: the same answers, more slowly.
- The package now states the license of its data files. The bundled data,
  and the files delineator downloads, are derived from MERIT Hydro and
  MERIT-Basins and are licensed under CC BY-NC-SA 4.0, not MIT. Before, the
  package declared only the MIT license. Its license is now
  `MIT AND CC-BY-NC-SA-4.0`, and a new `LICENSE-DATA` file gives the
  sources, the changes made to them, and how to cite them. Building the
  package needs hatchling 1.27 or later, the first to write core metadata
  2.4, which has the fields for them.
- `write_outputs` now respects `round_coordinates=False`. Before, it always
  rounded the watershed and river coordinates to 6 decimal places, and it did
  so in place, changing the GeoDataFrames passed to it.
- `write_outputs` no longer raises when the watershed is `None`, as it is when
  `delineate` fails. It writes whichever layers are present, and if there are
  none, logs a warning and writes nothing.
- `delineator.__version__` reported 2.2.5 in the 2.2.6 release.
- Parquet output (`output_format="parquet"`) failed with an `ImportError` on a
  plain install, because nothing installed `pyarrow`. It is now the optional
  extra `pip install "delineator[parquet]"`. Without it, choosing parquet
  fails at once with that install hint, instead of after the delineation.
- `delineate` now reports a bad option value, such as an unknown
  `--output-format`, as a one-line error instead of a traceback.
- `delineate` no longer crashes with a traceback when it can't write an output
  file, for example because the file is open in QGIS or ArcGIS. It names the
  file, skips that outlet, and exits with status 1 if nothing was written.
- Delineating very large watersheds used several hundred megabytes more memory
  than it needed. The query that groups the upstream unit catchments wrote
  every upstream ID into the SQL text, and SQLite copied that list many times:
  about 700 MB extra for the Amazon at its mouth. The IDs now go through a
  temporary table. Peak memory for that watershed falls from about 820 MB to
  510 MB, the query runs in about half the time, and long-running processes
  such as the web app no longer grow by several megabytes after each large
  delineation.
- In large megabasins, grouping the upstream unit catchments cost about 1 s
  per watershed, however small the watershed. SQLite walked the whole
  catchment hierarchy on every call, and in megabasin 62 (the Amazon) that
  meant about 900 MB of reads. The query now looks up only the upstream unit
  catchments, with a larger page cache while it runs. In megabasin 62, a
  229 km² watershed now takes 0.17 s instead of 1.33 s (warm file cache), and
  one of 12,500 km² 0.46 s instead of 1.62 s. Results are unchanged: they
  were identical on 731 test watersheds in all 60 megabasins.
- The notice about data left over from an older version now lists old
  version folders such as `v3`. Before, it noticed only the legacy `vector`
  and `raster` folders and `delineator*` folders, so an old version folder
  stayed on disk without a word.
- With `cache=True`, a cache full of continent-sized watersheds took about
  600 MB. It now takes about 240 MB, because the cached upstream IDs are kept
  as a compact array instead of a list of Python integers.
- `filled_area` could come out as `-0.0` for a watershed with no holes,
  because it is the difference between two separately measured areas.
  Filling can only add area, so `filled_area` is now never below 0.
- The rivers no longer include a stray point where the outlet reach is
  clipped to the watershed. The clip is a line, but where the reach steps
  diagonally through a pixel corner on the watershed boundary, it could
  also hold a point. Writing such rivers to a shapefile failed with
  "Geometry type of 'Geometry Collection' not supported". This happened at
  4 of 160 sample outlets in Iceland.
- For an outlet on a small tributary off its unit catchment's river reach,
  `delineate()` returned the reach as a 0 km "river": a point, or an empty
  line, where the reach met the watershed. That reach is not in the
  watershed, so the rivers are now `None`.
- Writing a GeoPackage over one from an earlier run kept the old file's
  layers that weren't written again. After `delineate --point A` then
  `delineate --point B --rivers false`, `watershed.gpkg` held B's watershed
  with A's rivers and outlets. `write_outputs` now replaces the file. Code
  that called it more than once to add layers to one GeoPackage must now
  write them all in one call.
- `delineate --csv` read a column synonym such as `comid`, `x` or `y` as
  `id`, `lon` or `lat` even when the CSV also had that column, which gave
  two columns of the same name. With `id` and `comid`, it crashed with an
  `AttributeError`; with `x`, `y`, `lat` and `lon`, every point failed. A
  synonym is now used only when the standard column is missing, and two
  synonyms for one missing column (`latitude` and `lat_dd`) are an error.
- `delineate --csv` accepted rows with a blank `id`. All of them wrote to
  `watershed_nan.gpkg`, each replacing the last. A blank `id` is now an
  error that gives its line number. Rows that are entirely empty, as at the
  end of some spreadsheet exports, are skipped.
- `delineate --csv` now names the output files with each `id` exactly as
  the CSV writes it. A CSV with only `id`, `lat` and `lon` columns and
  numeric ids wrote `watershed_6401070.0.gpkg` instead of
  `watershed_6401070.gpkg`; a blank among the ids did the same with any
  other columns. A USGS gage number such as `01646500` lost its leading
  zero, and an `id` of `NA` or `null` was read as blank.
- An `id` with a character that can't be in a file name failed when its
  outputs were written, with a warning that blamed a file open in another
  program. On Windows, an `id` with a colon such as `USGS:123` wrote the
  GeoPackage into a hidden NTFS stream of a file named `watershed_USGS`.
  Ids with `< > : " / \ | ? *` or control characters are now rejected
  before any delineation, on every platform.
- Ids that differ only in case, such as `A` and `a`, are now rejected as
  duplicates. On Windows and macOS their output files were the same files.
- Spaces around an `id` are now ignored. A CSV row such as `101 , 64.7, -21.6`
  wrote `watershed_101 .gpkg`. `delineate --point` with `--id ""` wrote
  `watershed_.gpkg`; a blank `--id` is now no id, as in `watershed.gpkg`.
- `delineate --csv` read a file whose rows all end with a comma with its
  columns shifted: `id` got the latitudes, `lat` the longitudes, and `lon`
  was blank, so every point failed. It is now read as its header says.
- `delineate --csv` now reports a file it can't read as a one-line error
  instead of a traceback: a folder, an empty file, a row with more fields
  than the header, or a file that isn't UTF-8. Excel's plain
  "CSV (Comma delimited)" on Windows isn't UTF-8 if the file has accented
  letters, as in Ölfusá; the error says to save it as "CSV UTF-8" instead.
- `delineate --output-dir` naming a file, not a folder, now fails at once.
  Before, the delineation ran, and writing its outputs then failed with a
  warning that blamed a file open in another program.
- `delineator_dir` no longer creates the data directory. It only reports
  where it is, and with a `DELINEATOR_DATA_DIR` that couldn't be created, it
  crashed with a traceback.
- With `snapping=False`, an outlet outside every unit catchment, such as a
  point just offshore that `search_dist` matched to the nearest catchment,
  returned a one-pixel watershed of 0.0 km² at the point itself, without a
  warning. It now fails with a warning that says why: with snapping off, the
  outlet is used as given, and there is no watershed there.
- Making a `DelineatorConfig` no longer creates directories. Without an
  `output_dir`, it made an empty `output` folder in the working directory,
  so `delineate()`, `trace_downstream()`, `downloader()`,
  `delineator_download` and every click in the web app left one behind; in
  a working directory where it couldn't be made, they all failed. It also
  created the data directory, and `delineate --data-dir` or
  `delineator_download --data-dir` with a path that couldn't be made
  crashed with a traceback. The output directory is now created when
  outputs are written, and the data directory when the first file is
  downloaded; if that fails, the download fails with a warning.
- Importing delineator no longer configures logging. The web app module,
  which the package imports, called `logging.basicConfig()`, so a program's
  own `logging.basicConfig(...)` after `import delineator` did nothing. The
  web app and the `delineate` and `delineator_download` commands now set
  up logging as they start, and their console output is unchanged.
- With `verbose=True`, each message was printed twice when logging was
  configured, as it always was after that import: once by delineator's own
  console handler and once by the root logger's. The console handler is now
  added only if no other handler would print the messages.
- `verbose=False` now turns the messages off again. Before, after one call
  with `verbose=True`, every later call in the process printed them too.
- `DelineatorConfig` now checks options that are changed after it is made,
  as the README suggests doing, the same way as at construction. Before,
  `config.output_dir = "out"` stored a string, and `write_outputs` failed
  with an `AttributeError`; `config.data_dir = "D:/data"` was not marked as
  a custom directory, so files downloaded into a `v4` subfolder of it; and
  invalid values such as `config.search_dist = -3` were accepted. A
  misspelled option, such as `config.highres = False`, is now an
  `AttributeError` that suggests `high_res`. Before, it added an attribute
  that nothing read.
- A leading `~` in `data_dir` or `output_dir` is now the home directory, as
  it already was in `DELINEATOR_DATA_DIR` and `DELINEATOR_OUTPUT_DIR`.
  `DelineatorConfig(output_dir="~/out")` wrote to a folder named `~` in the
  working directory. A blank `data_dir` or `output_dir` is now a
  `ValueError`; it was the working directory, so `--data-dir ""` downloaded
  the data files into whatever folder the command ran in.
- A copy of a default config made with `dataclasses.replace()` or
  `copy.replace()` looked for data files in the platform data directory
  itself instead of its `v4` subfolder, so it downloaded them again.
  A `data_dir` that is the same as the default is now the default, with
  its versioned layout. So `--data-dir` set to the platform data directory
  now also uses the `v4` subfolder; before, files went in it directly.
- The cache (`cache=True`, the web app's default) is now safe to use from
  several threads, as the web app does. One request could evict an entry
  that another had just found, which then failed with a `KeyError`.
- The web app:
  - Clicks now work after panning across the antimeridian, where the map
    shows another copy of the world. Their longitudes were outside
    -180 to 180, so the server rejected them.
  - "River reaches returned" was one short: 10 for 11 reaches, and 0 for
    a watershed with one.
  - A watershed without an area (`calc_area=False`) made the page report
    "Network or server error" instead of showing it. The area now shows
    as "—". An error in drawing a result is no longer reported as a
    network error.
  - "Outlet Lat" and "Outlet Lng" now show the snapped outlet, not the
    point clicked.
  - A request whose body, or whose `options`, is JSON but not an object,
    such as `[64.7, -21.6]`, is now a 400 error that says so. It was a
    500 Internal Server Error.
- `DelineatorConfig` accepted NaN and infinity for its numeric options.
  NaN passed every range check, so `fill_area_max=float("nan")` filled
  every hole, whatever its size. They are now a `ValueError`.
- `DelineatorConfig` accepted `num_stream_orders=True`, and any value of
  `verbose`. `output_format=5` raised an `AttributeError` instead of a
  `TypeError`.
- `DELINEATOR_AUTO_DOWNLOAD` is now read without case or surrounding
  spaces, and `no` and `off` turn downloads off too. On Windows,
  `set DELINEATOR_AUTO_DOWNLOAD=false && delineate ...` keeps the space
  before `&&`, so the value was `false ` and downloads stayed on. A value
  that isn't recognized now turns downloads off, with a warning. Spaces
  around `DELINEATOR_OUTPUT_DIR` are ignored, as they were for
  `DELINEATOR_DATA_DIR`.
- The warning for a data file that is missing and can't be downloaded
  now names the megabasin to download, as in
  `delineator_download --basin 76`. It showed a garbled placeholder.
- README: the PowerShell command that allows scripts to run, the link to
  the manuscript, and the version in the BibTeX citation.


## [2.2.6] - 2026-11-22

### Fixed

- Watersheds could leave out an upstream branch that does drain to the outlet
  ([#13](https://github.com/mheberger/delineator/issues/13)), a regression in
  2.2.5. The new check for which upstream unit catchments reach the outlet
  missed a branch whose inlet pixel lay on the edge of the raster window,
  because pysheds clears the window's outer ring of cells before tracing. The
  check now also counts edge cells that flow into the outlet's catchment.
- `delineator_download --data-dir DIR` (and `downloader(basin, data_dir=DIR)`)
  now saves the files directly in `DIR`, which is where `delineate --data-dir DIR`
  looks for them. Before, the files went into a version subfolder (`DIR/v3/`),
  so `delineate` couldn't find them and downloaded them again, or failed with
  `--no-downloads`.

### Changed

- `delineator_dir` now prints two lines: the data directory, and the folder
  the data files are actually in. For the default location, the files are in
  a version-named subfolder (e.g. `v3/`), so the old one-line output led users
  to the wrong folder. Scripts that read its output need updating.
- The `--data-dir` help for `delineate` and `delineator_download` now says to
  run `delineator_dir` to see the default.
- Simpler test for whether upstream unit catchments drain to the outlet. A
  MERIT-Basins unit catchment begins at the confluence where its upstream
  catchments flow in, and every river reach drains more than 25 km². So the
  outlet receives the upstream flow exactly when its snapped cell drains at
  least 25 km²; otherwise the watershed is only the local catchment above it.
  This replaces a second pysheds trace over the neighbouring catchments
  (including the edge-cell workaround for #13) with one lookup in the
  accumulation raster. The partial case (an outlet above a confluence within
  its unit catchment) cannot occur in MERIT-Basins and is no longer handled.
  Results on a sample of Iceland outlets are unchanged. With snapping off,
  the accumulation raster is now also required.


## [2.2.5] - 2026-11-21

### Fixed

- Watersheds no longer include upstream unit catchments that do not drain to
  the outlet. This happened when the outlet was on a small tributary within
  its unit catchment (most often when snapping to a low `stream_threshold_km2`,
  or with snapping disabled), and the result included all the drainage area
  entering that unit catchment from upstream. The code now checks, using the
  flow-direction raster, which upstream unit catchments actually drain to the
  outlet, and builds the watershed, area, and rivers from those alone. It also
  handles an outlet above a confluence within its unit catchment, keeping only
  the branch it sits on. Previously this check ran only with snapping
  disabled, and it was all-or-nothing.
- Fixed a crash (`UnboundLocalError`) in high-res mode with snapping disabled,
  when the outlet was on the river network of a multi-catchment watershed.
- In low-res mode, `area_km2` now includes the outlet's own unit catchment.
  It was previously left out, although the polygon included it.

### Changed

- The web map no longer uses the Carto basemap, which now requires an API
  key. The default basemap is now OpenStreetMap, which does not require a key.
- Removed the `DISCONNECT_TOL_DEG` constant, which the old check used.


## [2.2.4] - 2026-07-11

### Added

- Added indexes to the SQLite databases for faster lookups. Vector data
  files (.db) have been bumped to version 3.

### Removed

- The runtime no longer loads the SpatiaLite extension for point-in-polygon
  lookups. Benchmarking showed no performance advantage over the GeoPandas
  path (which reads the same R*Tree spatial index directly).
  This removes the optional `mod_spatialite`
  system dependency, the `USE_SPATIALITE` constant, and the `use_spatialite`
  parameter of `spatial._point_in_polygon_analysis`. The data files are
  unchanged (still SpatiaLite-format), and the offline data-prep pipeline in
  `data_mgmt/` still uses SpatiaLite to build them.


## [2.2.3] - 2026-07-10

### Fixed

- Fixed a crash when rivers were requested but none exist for the watershed
  (for example, coastal catchments have no river geometries) and coordinate
  rounding was enabled — which is the default configuration.
- `delineate()` no longer raises an error when a rivers database is missing
  or contains no record for the outlet's catchment. In keeping with its
  contract (log a warning and return rather than raise), it now returns the
  watershed without the `area_km2` attribute and logs a warning.
- Fixed a latent `KeyError` in low-res mode that could occur when every
  upstream unit catchment was aggregated into higher-level groups.
- A whitespace-only `DELINEATOR_DATA_DIR` environment variable is now
  ignored (falling back to the platform default data directory) instead of
  creating a directory with a whitespace name.
- All SQLite database connections are now closed promptly after use.
  Previously, `delineate()` left connections open, which could keep the
  `.db` data files locked for the life of the process, especially on Windows.

### Changed

- Input coordinates are now validated before any database connection or
  other resource is opened.
- `rasterio` is now declared as a direct dependency. It was previously
  relied upon transitively through `pysheds`, even though the package
  imports it directly.
- Internal code cleanup: removed unused helper functions, consolidated
  duplicate definitions of `KM_PER_DEGREE` and of the data-directory
  resolution logic into single sources of truth, and updated stale
  docstrings, comments, and developer documentation.

### Added

- New configuration option `cache` (default `False`). When enabled, the most
  expensive steps of delineation, querying the upstream unit catchments and
  dissolving their polygons into a single boundary, are cached in memory,
  keyed on the outlet's unit catchment. Repeated delineations whose outlets
  fall in the same unit catchment reuse the cached result, which is much
  faster for large watersheds (for outlets near the mouth of the Rio Negro,
  about 8 seconds for the first call and about 2.5 seconds for subsequent
  ones). The cache holds up to 64 watersheds and can be emptied with the new
  `delineator.clear_cache()` function. The local web app now enables caching
  by default, since map users often click several points along the same river.
- New regression tests covering the fixes above, including a check that
  all database connections are closed after delineation.

## [2.2.1] - 2026-07-06

### Changed

- All the configuration options that were previously in units of decimal degrees
  are now in units of kilometers, and those with units of number of pixels
  are now in units of square kilometers. The use of decimal degrees was looked
  down upon by a peer reviewer of the manuscript I submitted to a scientific journal. 
- Several configuration options have been renamed or changed:

#### Removed / replaced fields

| Old field | Old default | Replaced by | New default | Notes |
|---|---|---|---|---|
| `fill_threshold: int` | `100` (pixels on 3-arcsec grid) | `fill_area_max: float` | `1.0` (km²) | Hole-fill cutoff is now a real area, not a pixel count |
| `threshold_multi: int` | `5000` (upstream pixels) | `stream_threshold_km2: float` | `25.0` (km²) | Stream-definition threshold for outlet snapping, now in km² of drainage area |
| `threshold_single: int` | `300` (upstream pixels) | *(folded into adaptive logic)* | — | No longer a config field; small-catchment threshold is derived adaptively (see `ADAPTIVE_THRESHOLD_FRACTION` in `constants.py`) |
| `low_res_threshold: float` | `6e6` (km²) | *(removed)* | — | Auto-switch-to-low-res threshold is gone; low-res is controlled by `high_res` |

#### Units / defaults changed (same field name)

| Field | Old | New              | Change                                                                |
|---|---|------------------|-----------------------------------------------------------------------|
| `search_dist: float` | `0.1` decimal degrees | `5.0` kilometers | Unit changed to km; now validated to the range 0–10 km                |
| `simplify_tolerance: float` | `0.0008` decimal degrees | `0.1` kilometers | Unit changed to km  |
| `clean: bool` | `False` | `True`           | Default flipped — seam-cleaning is now on by default                  |

  
### Fixed

- The watershed area is now correctly reported when the configuration option
  `fill = True`. The attribute `filled_area` is now calculated and added to 
  the geodata attributes. This reports the area in km² for any of the "donut
  holes" in the watershed that were filled in. 
- A variety of minor code optimizations and cleanups. 

### Added

- Added documentation for how to output to parquet and flatgeobuf formats.
- The watershed geodata now contains the two fields: 
  - `area_km2`: The actual area of the final watershed, as delivered
  - `fill_area`: The area of any internal holes that have been filled, in km²
    This will be `0` if you chose `fill=False`, or if the script did not find any 
    donut holes to fill in.
- Added smoothing option for watersheds and rivers, similar to the 
  feature on the Global Watersheds web app.
- Added the configuration options to the demo web app.  

## [2.2.0] - 2026-07-05

### Fixed

- Improved the handling of multipart polygon features throughout the code. 
  Previously, scripts were not correctly handling "bowtie" polygons that 
  are attached at a single point. Small gaps in the split unit catchment 
  were also being filled in, even when configuration option `fill=False`.
- Created new unit catchment spatialite databases, with correct handling 
  of multipart features. Dangling features attached at a single point are 
  no longer dropped, and holes are no longer filled in. Users of old 
  versions will be prompted to re-download them and delete old copies.

### Added

- Added a new configuration option `round_coordinates`. The new default is to  
  round the coordinates in geodata files to 6 decimal places, saving disk space
  with minimal loss of precision (around 10 cm near the equator).
- Added a new configuration option `snapping`, defaulting to `True`. In certain
  (rare) cases, the user may want to disable to pour point snapping algorithm,
  for example, if they have implemented their own snapping algorithm. 

### Changed

- Rounded the fields `uparea` and `lengthkm` in the rivers databases to 2 digits. 
  Former entries like 8.252159925700308 are now 8.25.
- Converted the docstrings for all functions to NumPy format, including 
  `Parameters` and `Returns` sections. It is my hope that consistent, thorough
  documentation will help those who wish to modify the code or contribute. 

## [2.1.2] - 2026-06-29

### Fixed

- Fixed a bug where the `delineate()` function would fail if the script 
  cannot find the default data directory, which is always the case after
  a new installation.

### Changed

- Minor edits to the README.

## [2.1.1] - 2026-06-26

### Fixed

- Fixed a mistake that caused the watershed area to be overestimated by double-
  counting the area of the home unit catchment.

### Added

- Made the demo web app a part of the package.

### Changed

- Removed some print statements in `spatial.py` that were purely for testing.


## [2.1.0] - 2026-06-25

### Fixed

- Updated the vector data files to use the MERIT-Basins 'bugfix' release 
- Fixed a bug where unit catchment lookups were slow because the field `comid` 
  was not indexed in the vector unit catchment sqlite databases.

### Changed

- Updated requirements for `geopandas` to version 1.0 and up
- Added requirement for `pyogrio` version 0.7 and up

### Added

- New versions of the river and basins vector data files are now available.
- Added a routine to bust the cache for old versions of vector data files,
  fires on initialization of the DelineatorConfig class. This will delete old
  versions of the vector data files and re-download them as needed.


## [2.0.6] - 2026-06-10

### Fixed

- Made logging behavior consistent across all modules, and 
  more consistent with Python standards. Now shows warnings
  and critical errors in the console.

### Added

- Added new options to the configuration class: `verbose` 
  will show more detailed information in the console as
  the script runs and `calc_area` gives the option to 
  turn off the area calculation if it is not needed
  (default is True, and area calculation is still done).

## [2.0.5] - 2026-06-08

### Fixed

- Fixed bug where `split_catchment()` fails when raster data not found. 
  Now fails more gracefully -- logs a warning and returns `None`.

## [2.0.4] - 2026-06-08

### Changed

- Made it the default to download necessary data files when using the command-line interface.
- Detailed raster delineation in `merit_detailed.py` now fails gracefully when the raster is not available
  and emits a warning instead of raising an error.

## Added

- Added tests for the command-line interface.

## [2.0.3] – First release on PyPI, 2026-06-06

### Changed

- Major updates to `spatial.py` to ensure the use of the R*tree index for
  spatial lookups.
- Added the parameters for pour point snapping to the configuration class.
- Updated the documentation and added a README to the `examples` folder.


## [2.0.2] – Released on Test PyPI, 2026-06-07

### Fixed

- Fixed a bug where spatial lookups failed when `spatialite` was not installed
  on the user's machine by updating the `_find_with_geopandas` function.

## [2.0.1] – Released on Test PyPI, 2026-06-05

### Changed

- Eased requirement to Python 3.10+. Python 3.11+ is still recommended for speed. 

### Fixed

- Made updates to the basins geodata; coastal catchment with `comid = 0`
  caused the script to hang.

## [2.0.0] — Unreleased

Version 2.0 is a major rewrite. The project has been restructured from a
collection of scripts you edit and run into a proper Python package you install,
import, and call, while preserving all the core algorithms and data from v1.

### Added

- **pip-installable package** — `pip install delineator`. No more manually
  downloading scripts or editing paths.
- **Python API** — `delineate(lat, lng, config)` returns three
  GeoDataFrames (watershed, rivers, outlets) that callers can inspect,
  transform, or persist however they like.
- **CLI entry point** — `delineate` command with `--point`, `--csv`,
  `--output-dir`, `--output-format`, `--rivers`, `--outlets`, `--fill`,
  `--simplify`, `--high-res`/`--low-res`, and `--verbose` flags.
- **`DelineatorConfig` dataclass** — all settings in one validated object,
  replacing the manually-edited `config.py` file. Invalid values raise a
  descriptive `TypeError` or `ValueError` at construction time.
- **Automatic data download** — data files are fetched on first use via
  `pooch` and cached in the platform's standard data directory
  (`platformdirs`). No more manual downloading and path configuration.
- **`delineator_download` CLI command** — pre-download data for a given
  megabasin before running delineation.
- **`delineator_dir` CLI command** — print the data cache location.
- **`DELINEATOR_DATADIR` environment variable** — override the cache
  location without touching code.
- **Hierarchical Spatial Aggregation** — pre-computed nested catchment
  polygons at five size levels (L0–L4) are stored in SQLite. Large
  watersheds are now assembled by dissolving a small number of large
  pre-aggregated polygons rather than thousands of unit catchments,
  dramatically reducing processing time for basins like the Amazon or
  Mississippi.
- **SQLite-backed geodata** — all vector data (catchments, rivers,
  megabasin boundaries) is stored in SQLite/SpatiaLite databases with
  spatial indexes, replacing the ESRI shapefiles used in v1. SQL queries
  replace in-memory GeoDataFrame operations for the most expensive lookups.
- **Bundled Iceland data** — megabasin 27 data ships with the package so
  first-time users can run immediately with no download step.
- **`write_outputs()` utility** — a single function to write watershed,
  rivers, and outlets to disk in any supported format.
- **GeoParquet output** — `output_format="parquet"` is now supported
  alongside GeoPackage, GeoJSON, Shapefile, and KML.
- **`clean` option** — small buffer/unbuffer pass to repair seam artifacts
  in the watershed polygon.
- **`outlets` output layer** — the snapped outlet point (and the original
  requested point) are returned and optionally written to disk.
- **Interactive web map example** (`examples/webapp.py`) — a single-file
  Flask + Leaflet application that serves a click-to-delineate map at
  `http://localhost:5000`.
- **`examples/` directory** — `demo_core.py` (API usage across multiple
  continents), `demo_cli.py` (CLI testing harness), and
  `sample_outlets.csv` (ten outlet points spanning six continents).
- Python 3.12+ is now required.

### Changed

- **Script → package structure** — source code moved to `src/delineator/`
  with a `pyproject.toml` build definition. The old `delineate.py`,
  `config.py`, and `py/` module directory are gone.
- **Configuration** — settings previously scattered across `config.py`
  uppercase constants (`HIGH_RES`, `FILL`, `OUTPUT_EXT`, etc.) are now
  fields on `DelineatorConfig` (`high_res`, `fill`, `output_format`, etc.).
- **Data format** — input data has moved from MERIT-Basins shapefiles to
  purpose-built SQLite databases. The new format is smaller, faster to
  query, and requires no separate spatial index creation step.
- **River network traversal** — the recursive `addnode()` function that
  walked the river network in v1 has been replaced with SQL-based upstream
  queries against the SQLite databases.
- **Pickle caching removed** — v1 cached GeoDataFrames as `.pkl` files to
  amortize the cost of reading shapefiles. The SQLite backend is fast
  enough that this workaround is no longer needed.
- **Map output removed** — the v1 `MAKE_MAP` option that produced a
  standalone HTML viewer (`.js` + `_viewer.html`) has been removed.
  The new `examples/webapp.py` provides a more capable replacement.
- **`OUTPUT_CSV` removed** — the per-run `OUTPUT.csv` summary file is no
  longer produced by default. Callers can inspect the returned GeoDataFrames
  directly.
- **Area matching removed** — the `MATCH_AREAS` / `AREA_MATCHING_THRESHOLD`
  pour-point relocation feature from v1 is not present in v2.
- **`low_res_threshold` default raised** — v1 defaulted to 50,000 km²;
  v2 defaults to 6,000,000 km² (effectively disabled for most use cases,
  since the SQLite/aggregation backend is fast enough for large basins).
- Minimum supported Python version raised from 3.9 to 3.12.

### Fixed

- Outlet snapping is now more robust: `search_dist` defaults to 0.1°
  (vs. 0 in v1), reducing silent failures for coastal or near-coastal
  outlets.
- Coordinate validation now raises clear errors for out-of-range or
  non-finite lat/lon values rather than failing silently downstream.



## [1.3] — 2023-11-16

### Changed

- Upgraded Python library dependencies.



## [1.2] — 2023-09-28

### Added

- Pickle file caching for GeoDataFrames — avoids re-reading shapefiles and
  rebuilding spatial indexes on repeated runs, improving performance.
- Automatic creation of output directories if they do not exist.

### Fixed

- Input shapefiles with missing `.prj` files (introduced in a MERIT-Basins
  upstream bugfix release) are now handled gracefully.



## [1.1] — 2023-09-21

### Fixed

- Rare bug where the dissolve step produced a `MultiPolygon` instead of
  the expected `Polygon`, causing downstream errors.



## [1.0] — 2022-11-11

Initial release.

- Watershed delineation from a CSV of outlet points using MERIT-Hydro and
  MERIT-Basins data.
- Hybrid raster/vector approach: vector unit catchments for the bulk of the
  upstream area; `pysheds` raster flow-direction for the terminal catchment.
- High-resolution and low-resolution modes.
- Output to GeoPackage, GeoJSON, or Shapefile via GeoPandas.
- Optional interactive HTML map viewer (`MAKE_MAP` in `config.py`).
- Sample data for Iceland bundled in the repository.
- Configuration via `config.py`.

[3.1.0]: https://github.com/mheberger/delineator/compare/v3.0.0...v3.1.0
[3.0.0]: https://github.com/mheberger/delineator/compare/v2.2.6...v3.0.0
[2.2.6]: https://github.com/mheberger/delineator/compare/v2.2.5...v2.2.6
[2.2.5]: https://github.com/mheberger/delineator/compare/v2.2.4...v2.2.5
[2.2.4]: https://github.com/mheberger/delineator/compare/v2.2.3...v2.2.4
[2.2.3]: https://github.com/mheberger/delineator/compare/v2.2.0c...v2.2.3
[2.2.0]: https://github.com/mheberger/delineator/compare/v2.1.1...v2.2.0
[2.1.1]: https://github.com/mheberger/delineator/compare/v2.0.4...v2.1.1
[2.0.4]: https://github.com/mheberger/delineator/compare/v1.3...v2.0.4
[1.3]: https://github.com/mheberger/delineator/compare/v1.2...v1.3
[1.2]: https://github.com/mheberger/delineator/compare/v1.1...v1.2
[1.1]: https://github.com/mheberger/delineator/compare/v1.0...v1.1
[1.0]: https://github.com/mheberger/delineator/releases/tag/v1.0
