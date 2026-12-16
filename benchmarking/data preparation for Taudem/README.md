# Preparing MERIT-Hydro for TauDEM

Scripts in this folder are for preparing **MERIT-Hydro** raster data for use with  **TauDEM**.

MERIT-Hydro encodes D8 flow direction as powers of two (the ESRI/ArcGIS
convention), whereas TauDEM uses the integers 1–8. The grids therefore have to
be re-coded before any TauDEM function will interpret them correctly. 

After re-coding, flow accumulation and a stream raster are computed with TauDEM, 
and the outputs are compressed for storage.

Data are organized by MERIT level-2 (Pfafstetter) basin, each with a two-digit
code (e.g. `33`, `74`); the leading digit indicates the broad continental
region.



## Files

### `make_taudem_fdir.py` (December 2026)

Builds the TauDEM flow-direction rasters used by the benchmark harness
(`taudem_fdir` in each experiment's `bench_config.json`) from delineator's v4
rasters, so that all three tools read the same data. It needs no QGIS: it
reads each v4 `flowdir##.tif` (masked to its megabasin), re-codes every cell
through a lookup table, and writes `fdir_taudem_v4/flowdir##.tif` with the
same grid. Each file is then read back and compared cell by cell with the
re-coded source. A value outside the table stops the script.

```powershell
.venv\Scripts\python.exe "benchmarking\data preparation for Taudem\make_taudem_fdir.py" `
    --src-dir C:\Users\mheberger\Documents\watershed_app\static\data `
    --dst-dir C:\Data\GIS\MERITHydro\fdir_taudem_v4
```

The output is uint8 with nodata 0: river mouths (0), ocean and cells outside
the megabasin (247), and inland sinks (255) all become 0. The QGIS script below
left sinks as 255. A sink drains nowhere either way, so no watershed changes.

**Layout.** delineator's v4 flowdir rasters use 256×256 tiles and ZSTD, but
TauDEM 5.5 can't read ZSTD: it bundles GDAL 3.10.3, whose GeoTIFF driver has
DEFLATE, LZMA, LZW and PACKBITS, but not ZSTD or LERC. Four layouts were
compared on megabasins 23 and 27 (`--layout`), timing TauDEM's GageWatershed
on one outlet each (warm, median of 3, 4 MPI processes):

| Layout | Size, 23 (MB) | Write, 23 (s) | TauDEM read, 23 (s) | GageWatershed, 23 (s) | GageWatershed, 27 (s) |
|---|---|---|---|---|---|
| strips, DEFLATE 6 (old layout) | 86.5 | 14 | 8.26 | 47.9 | 12.5 |
| **256 tiles, DEFLATE 6 (default)** | **79.1** | **16** | **8.64** | **48.1** | **12.5** |
| 256 tiles, DEFLATE 9 | 76.9 | 48 | 9.87 | 48.9 | 12.3 |
| 256 tiles, LZMA 6 | 83.0 | 45 | 13.66 | 53.2 | 14.6 |

All four gave the same watershed. For TauDEM, which reads the whole raster,
the layout hardly matters; tiles with DEFLATE 6 are about 9% smaller than
strips at the same speed. DEFLATE 9 saves 3% more but takes three times as
long to write, and LZMA is bigger and slower than both. (The old unmasked
`fdir_taudem/flowdir23.tif` was 133 MB.)

On megabasin 27, a copy re-coded from the v3 (unmasked) raster in the old
strip layout took 11.63 s (median of 4), against 11.55 s for the masked raster
in strips and 11.68 s in tiles, with the same watershed. Iceland's mosaic is
mostly ocean, though, so the mask removed only 5% of its cells with a flow
direction (29.6 to 28.2 million). Continental mosaics take in far more land
from neighbouring megabasins: the mask removes 37% of those cells in
megabasin 23 (430 to 272 million) and 32% in 62 (1,199 to 816 million). On
megabasin 23, the old `fdir_taudem/flowdir23.tif` (mosaic, strips, 133 MB) and
the new file (masked, tiles, 79 MB) gave the same watershed in the same time:
GageWatershed took 44.9 s and 44.4 s (medians of 3; runs ranged from 39 to
47 s). TauDEM's time follows the raster's extent, not the number of cells with
a direction, so the masked rasters leave its times comparable with the runs
made with `fdir_taudem` up to November 2026. The December 2026 re-runs of
Experiments 3 and 4 bore this out: the median outlet's TauDEM time was within
2% of November's, warm and cold, in both experiments.

`make_taudem_fdir.py` built all 60 rasters in 35 minutes (verification
included) on 14 December 2026: 6.20 GB in all, against 12 GB for the old
`fdir_taudem` and 6.05 GB for delineator's ZSTD files.

### `qgis_reclassify_merit_fdir_for_TauDEM.py`

Superseded by `make_taudem_fdir.py`. It made the `fdir_taudem` rasters used in
the benchmark runs up to November 2026, from the v3 (unmasked) rasters.

Run from the **Python console inside QGIS**. For each basin it:

1. Reclassifies `flow_dir_basins/flowdir##.tif` from MERIT-Hydro codes to
   TauDEM codes with `native:reclassifybytable` (Int16 output, exact-match
   ranges).
2. Compresses the result with `gdal:translate` (`COMPRESS=DEFLATE`) into
   `fdir_taudem/flowdir##.tif`, then deletes the temporary file.

The two-step approach exists because `reclassifybytable` ignores compression
options — its raw output is uncompressed and can exceed 3 GB per basin, so a
GDAL pass is used to shrink it. The working directory is hard-coded to
`C:/Data/GIS/MERITHydro`.

### `make_stream_rasters_4_taudem.bat`

Runs TauDEM's `Threshold` tool on each basin's accumulation grid:

```bat
mpiexec -n 4 Threshold -ssa accum##.tif -src streams##.tif -thresh 3000.0
```

Cells whose contributing area is ≥ 3000 cells become stream cells (`1`); all
others become `0`. At MERIT-Hydro's ~90 m resolution, 3000 cells is roughly
24 km² near the equator (smaller at higher latitudes, since `AreaD8` counts
cells rather than ground area). Output: `streams##.tif`.

### `stream_rasters_compress.bat`

Copies each `streams##.tif` into the sibling `../streams/` folder with DEFLATE
compression via `gdal_translate`. TauDEM writes uncompressed GeoTIFFs, so this
is purely for saving disk space.



## Flow-direction encoding conversion

This is the core of the re-coding. MERIT-Hydro uses powers of two clockwise from
east. This is sometimes called the ESRI standard, although it appears that the 
original source is a paper by Jenson and Domingue (1988). 

**MERIT Flow Direction Encoding**

![MERIT Flow Direction](MERIT_Flow_Direction.png)

**TauDEM Flow Direction Encoding:**

![TauDEM Flow Direction](TauDEM_Flow_Direction.png)

| Direction                   | MERIT-Hydro | TauDEM     |
|-----------------------------|------------:|-----------:|
| East                        | 1           | 1          |
| Southeast                   | 2           | 8          |
| South                       | 4           | 7          |
| Southwest                   | 8           | 6          |
| West                        | 16          | 5          |
| Northwest                   | 32          | 4          |
| North                       | 64          | 3          |
| Northeast                   | 128         | 2          |
| River mouth (outlet to sea) | 0           | 0          |
| Ocean / undefined           | 247         | -32768     |
| Inland sink                 | -1          | -1         |

Notes on the special values:

- **`247` → NoData.** MERIT-Hydro stores "undefined (ocean)" as `−9` in a
  *signed* byte. When the basin GeoTIFFs are read as an *unsigned* byte, `−9`
  appears as `247` (256 − 9), which is the value the table targets.


## Requirements

- The repository's virtual environment (rasterio, numpy, delineator) — for
  `make_taudem_fdir.py`.
- **QGIS** (with the Processing framework / GDAL provider) — for the old
  reclassify script.
- **TauDEM** with an MPI runtime (`mpiexec` on the PATH) — for `Threshold` (and
  `AreaD8`).
- **GDAL** command-line tools (`gdal_translate` on the PATH) — for compression.

The batch files are written for Windows.



## Expected directory layout

Relative to `C:/Data/GIS/MERITHydro`:

```
MERITHydro/
├── flow_dir_basins/      # input: MERIT-Hydro flowdir##.tif (powers of 2)
├── fdir_taudem_v4/       # make_taudem_fdir.py output, from the v4 rasters
├── fdir_taudem/          # old QGIS output, from the v3 rasters (November 2026 runs only)
│   ├── flowdir##.tif
│   └── temp.tif          # transient, deleted by the script
├── <work dir>/           # accum##.tif and streams##.tif (steps 2–3)
└── streams/              # output of step 4: compressed stream rasters
```

The batch files assume the current working directory holds the `accum##.tif`
and `streams##.tif` grids and write the compressed streams to `../streams/`.
