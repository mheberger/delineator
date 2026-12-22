# Merge MERIT-Hydro tiles 

Matthew Heberger
June 2022

To use MERIT-Hydro raster data for watershed delineation, we need to first
merge the 5° × 5° tiles to cover larger areas, or what I call "megabasins."

I previously experimented with the GRASS GIS "virtual raster" feature, 
but could not get it to work. 

I used QGIS to do some sample merges, then scripted the remaining
ones with Python. QGIS has a very helpful feature where you can 
get the Python equivalent of any processing step you've set up using
the user interface. In the command window, at the bottom left, click:
Advanced > Copy as Python command. You can then take this command, 
copy it to the Python console, and customize it, for example, insert
it in a loop to run repeatedly. 

The lookup table that shows which tiles belong to which basin are in
`basins_tiles.csv`. 

I created this by doing a Union in QGIS between two data layers:

- `wmobb_basins.shp` - World Meteorological Organization (WMO) Basins - 
MERIT follows the same organization. (Source)[https://www.bafg.de/GRDC/EN/02_srvcs/22_gslrs/223_WMO/wmo_regions_node.html]

- `merit_tiles_5_degree.shp` - I created this polygon layer in QGIS with the 
command Vector > Research Tools > Create Grid. 

I output the merged, megabasin-scale flow direction and flow accumulation
raster data as GeoTiff files, using two scripts. Note that these are
designed to be run from the Python console in QGIS. Access with: 
Plugins > Python console.

- qgis_merge_accum_rasters.py
- qgis_merge_flowdir_rasters.py

Since December 2026, both kinds of raster can also be merged without QGIS, using
`merge_rasters.py`. Its output is identical to that of the QGIS scripts. It reads
the tile list from the `basins_tiles.csv` in this folder. If a megabasin's tile is
missing, it says so and doesn't merge that megabasin, where QGIS leaves a gap.

```powershell
.venv\Scripts\python.exe data_mgmt\0_raster\merge_rasters.py accum C:\path\to\accum_tiles C:\path\to\merged --basin 35
.venv\Scripts\python.exe data_mgmt\0_raster\merge_rasters.py flowdir C:\path\to\fdir_tiles C:\path\to\merged --basin 35
```

## Masking the rasters to their megabasin

November 2026

Because each mosaic contains every tile that touches a megabasin, about 40% of
each file's compressed size is land from *neighbouring* megabasins. delineator
never reads it, because `merit_detailed._split_catchment` zeroes every pixel outside
the home unit catchment right after reading the window. `mask_rasters.py` sets
those pixels to a constant (accum → 0, flowdir → 247), which compresses to
almost nothing. It keeps the union of the megabasin polygon from `megabasins.db`
(buffered by 2 pixels) and all unit catchments in `l0_basins` of `basins{NN}.db`, so
every pixel the code can read is preserved. The two sources differ by a few
thousand pixels per megabasin, so the catchments are needed.

```powershell
.venv\Scripts\python.exe data_mgmt\0_raster\mask_rasters.py C:\path\to\data C:\path\to\masked --verify-source
```

`--verify-source` checks the input rasters against `constants.HASHES` first.
Afterwards, regenerate `constants.HASHES` (see `5_hashes/`).

The script also rewrites the files in a new layout, chosen from benchmarks on
megabasin 62:

| Raster  | Layout         | Compression                                              |
| ------- | -------------- | -------------------------------------------------------- |
| flowdir | 256×256 tiles  | `ZSTD`, level 9                                          |
| accum   | 256×256 tiles  | `LERC_ZSTD`, `MAX_Z_ERROR=0` (lossless), ZSTD level 15   |

- **Read speed:** a unit catchment's read window is only about 100×100 pixels at
  the median. With the old one-row strips, each read decompressed whole
  42,000-pixel rows. With 256 tiles, the three window reads per outlet take about
  7 ms instead of 81 ms, and the median `delineate()` call takes 164 ms instead of
  278 ms. 512 tiles were slower in the tail; 128 tiles were no faster and bigger.
- **Size:** masking alone takes the 120 rasters from 42.3 GB to about 24.7 GB.
  That includes 1.45 GB of dead space inside the old `accum86.tif`, which any rewrite
  removes. The new layout saves another 20–30% (measured on megabasins 27, 41 and
  62), for roughly 17–20 GB in total. LERC_ZSTD makes accum about 20% smaller than
  ZSTD alone and adds about 0.5 ms per outlet to the reads. After the final run
  (re-masked on 30 November 2026, once the coastal catchments were added), the
  120 rasters total 19.7 GB.
- **Rejected:** `PREDICTOR=2` makes these files bigger. DEFLATE level 9 is far too
  slow to write (over 16 minutes for `accum62.tif`, against 78 s at the default).
  ZSTD level 15 for flowdir is only 1% smaller and takes 4× as long to write.

Reading ZSTD and LERC_ZSTD needs a GDAL built with both, as rasterio's wheels
are (checked with rasterio 1.5.2 / GDAL 3.12). `--strip` writes the original
layout (DEFLATE, one row per strip) instead.

