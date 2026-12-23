# delineator: Global Watershed Delineation with Python

[![Python](https://img.shields.io/python/required-version-toml?tomlFilePath=https://raw.githubusercontent.com/mheberger/delineator/main/pyproject.toml)](https://pypi.org/project/delineator/)
[![Release](https://img.shields.io/github/v/release/mheberger/delineator)](https://github.com/mheberger/delineator/releases)
[![License](https://img.shields.io/github/license/mheberger/delineator)](#license)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.7314287-blue)](https://zenodo.org/badge/latestdoi/564865701)

A Python package for fast, accurate watershed delineation for any point 
on Earth's land surface, using a hybrid of vector- and raster-based methods with
data from 
[MERIT-Hydro](https://global-hydrodynamics.github.io/MERIT_Hydro/) 
and [MERIT-Basins](https://www.reachhydro.org/home/params/merit-basins). Features include:

- Near-global coverage (excludes Greenland, Antarctica, and some small islands).
- Returns watershed, river network, and outlet points.
- Output to multiple formats: GeoPackage, GeoJSON, Shapefile, KML, GeoParquet.
- Includes a local web app for interactive exploration.
- Bundled sample data for Iceland; other regions download automatically on first use.

![Local web app demo screenshot](docs/demo_screenshot.png)

## Contents

- [Installation](#installation)
- [Quick Start](#quick-start)
- [Dependencies and computational requirements](#dependencies-and-computational-requirements)
- [Command line reference](#command-line-reference)
- [Configuration reference](#configuration-reference)
- [Downstream flow paths](#downstream-flow-paths)
- [Building blocks (provisional)](#building-blocks-provisional)
- [Data files](#data-files)
- [Always review your results!](#always-review-your-results)
- [Interactive local web app](#interactive-local-web-app)
- [Algorithm](#algorithm)
- [Citation](#citation)
- [License](#license)
- [Contributing](#contributing)


## Installation

Requires Python ≥ 3.10. Python 3.11+ is recommended for speed. It is highly
recommended to install in a fresh virtual environment to avoid dependency 
conflicts. On Python 3.15, installation currently needs a C compiler; see the
[note on Python 3.15](#python-315) below.

**macOS/Linux:**

```bash
python3 -m venv venv
source venv/bin/activate
pip install delineator
```

**Windows Command Prompt:**

```cmd
python -m venv venv
venv\Scripts\activate
pip install delineator
```

Note: for some Windows setups, you may need to use `py` instead of `python`.

**Windows Powershell:**

```powershell
python -m venv venv
.\venv\Scripts\Activate.ps1
pip install delineator
```

You may also hit an execution policy error the first time:

```
venv\Scripts\Activate.ps1 cannot be loaded because running scripts is disabled on this system.
```

Fix it, once for your user account, with:

```powershell
Set-ExecutionPolicy -ExecutionPolicy RemoteSigned -Scope CurrentUser
```

**Optional: GeoParquet output.** Writing `parquet` files needs the `pyarrow`
package, which adds about 90 MB, so it isn't installed by default. To include it:

```bash
pip install "delineator[parquet]"
```


## Quick start

The `delineator` package comes bundled with data for Iceland, letting you test or demo the software
immediately after installation, without needing to download large data files.

### Command line usage

```bash
delineate --point 63.938 -21.004
```

This creates the watershed for the Ölfusá River at Route 1 in Iceland.
Output is written to `./output/watershed.gpkg` in your current directory, 
with layers for the watershed boundary, river network, and outlet points
(requested and snapped to the river centerline). Run it again and the new
watershed goes in `watershed_2.gpkg`, and so on: earlier outputs are never
replaced. To name the file yourself, use `-o`, as in `-o olfusa.gpkg`.

Here is an example of the output displayed in QGIS:

![Example output](docs/example_output.png)

You can enter coordinates for watershed outlets almost anywhere in the 
world, and the package will attempt to download the necessary data files. 
See the section **Data Files** below for details. 

### Python script usage

Alternatively, you can use the `delineate()` function in your 
own Python scripts or notebooks.

```python
from delineator import delineate, write_outputs

# The delineate function returns three GeoDataFrames
# Note the order of latitude, longitude!
watershed_gdf, rivers_gdf, outlets_gdf = delineate(63.938, -21.004)

# Do whatever you wish with the resulting GeoDataFrames.
# This utility function will write them to disk in one line, and returns the
# paths of the files it wrote: here, output/watershed_olfusa.gpkg
write_outputs(watershed_gdf, rivers_gdf, outlets_gdf, id="olfusa")

# Or name the file yourself (output/olfusa.gpkg), and keep any earlier
# file of that name by writing to olfusa_2.gpkg instead
write_outputs(watershed_gdf, rivers_gdf, outlets_gdf, name="olfusa", overwrite=False)
```

To follow the water the other way, from a point down to the sea, see
[Downstream flow paths](#downstream-flow-paths).


## Dependencies and computational requirements

### Software dependencies

`delineator` requires Python ≥ 3.10. All dependencies are open-source Python
packages installed automatically from [PyPI](https://pypi.org/) by `pip`.

**Supported operating systems.** The package is developed and tested on
Windows, macOS, and Linux, and any of these is a safe choice. This is not a
limitation of `delineator` itself, which is pure Python, but of its
geospatial dependencies: the underlying C libraries (GDAL, GEOS, PROJ) reach
Python through packages such as `rasterio`, `shapely`, `pyproj`, and
GeoPandas's I/O engine, and the maintainers of those packages publish
pre-built binary wheels on PyPI only for these three operating systems (on
common CPU architectures: 64-bit x86 for all three, plus Apple Silicon on
macOS and ARM64 on Linux). On those platforms `pip install delineator`
pulls in everything with no compiler or separate GIS software needed.

Other Unix-like systems, including FreeBSD, are not covered by PyPI wheels.
`delineator` has no platform-specific code, so it can in principle run
anywhere the geospatial stack is available, but you would have to obtain that
stack another way — for example the FreeBSD Ports collection packages GDAL,
GEOS, PROJ, and their Python bindings — rather than through `pip`. This path
is untested and unsupported here.

Dependencies:

| Package                                                  | Minimum version | Role in `delineator`                                              |
|----------------------------------------------------------|-----------------|-------------------------------------------------------------------|
| [click](https://click.palletsprojects.com/)              | 8.2             | Command-line interface                                            |
| [Flask](https://flask.palletsprojects.com/)              | 3.1             | Local web app (`delineator_serve`)                                |
| [GeoPandas](https://geopandas.org/)                      | 1.0             | Vector geodata handling and output to file formats                |
| [NumPy](https://numpy.org/)                              | 1.24            | Array operations on raster data                                   |
| [pandas](https://pandas.pydata.org/)                     | 2.0             | Tabular data (batch CSV input, attribute tables)                  |
| [platformdirs](https://platformdirs.readthedocs.io/)     | 3.0             | Locating the per-user data directory on each OS                   |
| [Pooch](https://www.fatiando.org/pooch/)                 | 1.7             | Downloading data files with SHA-256 verification                  |
| [pyproj](https://pyproj4.github.io/pyproj/)              | 3.6             | Geodesic (ellipsoidal) area calculations                          |
| [pysheds](https://github.com/mdbartos/pysheds)           | 0.5             | Raster delineation of the outlet's unit catchment                 |
| [rasterio](https://rasterio.readthedocs.io/)             | 1.3             | Reading flow-direction and flow-accumulation rasters              |
| [Requests](https://requests.readthedocs.io/)             | 2.28            | Checking remote file sizes before download                        |
| [Shapely](https://shapely.readthedocs.io/)               | 2.0             | Geometry operations (dissolve, simplify, etc.)                    |
| [tqdm](https://tqdm.github.io/)                          | > 4.67          | Download progress bars                                            |

Vector data is stored in SQLite databases and read with Python's built-in
`sqlite3` module; no database server or SpatiaLite extension is required at
runtime.

<a id="python-315"></a>
**Python 3.15.** `pysheds` declares
[scikit-image](https://scikit-image.org/) as a required dependency, so `pip`
always installs it, even though `delineator` never calls the one `pysheds`
function that uses it. As of November 2026, scikit-image publishes no
pre-built wheels for Python 3.15, so `pip` tries to compile it from source.
That fails unless a working C/C++ toolchain is installed (on Windows, a recent
Visual Studio Build Tools with a current Windows SDK; older toolchains fail
with `Cannot open include file: 'stdalign.h'`). Until those wheels are
published, the simplest option is to install `delineator` with Python 3.14 or
earlier.

### Computational requirements

The package is designed to run on an ordinary desktop or laptop computer.
It runs in a single Python process on a single CPU core, with no GPU,
parallel-computing, or internet-server requirements.

- **Memory:** Delineation avoids loading whole datasets into memory: rasters
  are read only in a window around the outlet's unit catchment, and vector
  data is fetched with indexed SQL queries. Delineating the bundled example
  watershed in Iceland (5,754 km²) has a measured peak memory footprint of
  about 310 MB, including the Python interpreter and all imported libraries.
  The Amazon at its mouth (5.9 million km²) peaks at about 510 MB.
  Any machine with 8 GB of RAM is more than sufficient, even for
  continental-scale watersheds like the Amazon. The optional
  [cache](#caching) adds a few megabytes in typical use, and at most about
  250 MB if it fills up with continental-scale watersheds.
- **Speed:** On a circa-2020 laptop (Intel Core i7-10610U @ 1.80 GHz, 32 GB
  RAM), watersheds of roughly 40,000–86,000 km² take about 0.5–1.5 seconds
  each (median 0.8 s; see the `benchmarking` folder in this repository).
  Delineating the largest watersheds on Earth, such as the Amazon at its 
  mouth, takes under 20 seconds.
- **Disk space:** The installed package includes about 147 MB of bundled
  data: the files for Iceland and the outlines of all the megabasins.
  Additional regions download on demand,
  ranging from about 18 MB to 3 GB per megabasin. The complete
  global dataset is about 58 GB, but you only need the megabasins that
  contain your outlet points.
- **Network:** An internet connection is needed only to install the package
  and to download data files on first use of each region. After that,
  everything runs offline.


## Command line reference

```bash
# Single point
delineate --point 63.938 -21.004

# Exclude rivers and outlet points from the output
delineate --point 63.938 -21.004 --rivers false --outlets false

# Trace the flow path from the point down to the sea, instead of the watershed
delineate --point 63.938 -21.004 --flowpath

# Name the output file. Its extension sets the format, and a file of that name is replaced.
delineate --point 63.938 -21.004 -o olfusa.gpkg
delineate --point 63.938 -21.004 -o D:/watersheds/olfusa.geojson

# Output different file formats
delineate --point 63.938 -21.004 --output-format geojson
delineate --point 63.938 -21.004 --output-format shp
delineate --point 63.938 -21.004 --output-format kml
delineate --point 63.938 -21.004 --output-format parquet  # needs: pip install "delineator[parquet]"

# Batch delineation of multiple outlet points in a CSV file
delineate --csv outlets.csv

# Custom output directory
delineate --csv outlets.csv --output-dir /path/to/output/

# List all the command line options
delineate --help
```

Command line options for `delineate`:

| Option                             | Default          | Description                                                                                                  |
|------------------------------------|------------------|--------------------------------------------------------------------------------------------------------------|
| `--point LAT LON`                  |                  | Delineate the watershed for a single outlet point. Use either `--point` or `--csv`, not both.                |
| `--id TEXT`                        |                  | ID for the watershed, appended to the output file names (used with `--point`).                               |
| `-o, --output FILE`                |                  | Output file for a single `--point`, such as `olfusa.gpkg`. Its extension sets the format. See [Output files](#output-files). |
| `--csv PATH`                       |                  | CSV file of outlet points for batch delineation (see format below).                                          |
| `--data-dir PATH`                  | system default   | Directory for input data files. Run `delineator_dir` to see the default.                                     |
| `--auto-download / --no-downloads` | auto-download    | Whether to download missing data files automatically.                                                        |
| `--high-res / --low-res`           | `--high-res`     | High-res mode refines the boundary near the outlet with raster methods; low-res is faster but less accurate. |
| `--output-dir PATH`                | `./output/`      | Directory for output files.                                                                                  |
| `--output-format TEXT`             | `gpkg`           | Output format: `gpkg`, `geojson`, `shp`, `kml`, or `parquet`. With `-o`, the default is its extension.       |
| `--fill [true\|false]`             | `true`           | Fill interior gaps or "donut holes" in the watershed.                                                        |
| `--rivers [true\|false]`           | `true`           | Include the upstream river network in the output.                                                            |
| `--outlets [true\|false]`          | `true`           | Include the requested and snapped outlet points in the output.                                               |
| `--flowpath`                       | off              | Trace the flow path from each point down to the sea or an inland sink, instead of delineating its watershed. See [Downstream flow paths](#downstream-flow-paths). |
| `--simplify`                       | off              | Simplify the geometry of the watershed and rivers, or the flow path.                                         |
| `--verbose`                        | off              | Show more information on the script's progress.                                                              |

Other options in the [Configuration reference](#configuration-reference) below are
available only from Python, through `DelineatorConfig`.

For batch delineation, the CSV file must contain at minimum `id`, `lat`, and `lon` columns.
Other columns are OK but will be ignored by the script. Common synonyms such as `latitude`,
`lng` or `site_id` are accepted when the CSV has no column by the standard name. Each `id`
names its output files, so it must be present, unique (ignoring case), and free of the
characters `< > : " / \ | ? *`. Example CSV file:

```
id,lat,lon,name
6401070,64.71072,-21.60337,Nordhura River at Stekkur
6401080,64.69229,-21.41046,Hvita River at Kljafoss
6401090,63.93796,-21.00666,Olfusa River at Selfoss
```

### Output files

When `--output-format gpkg` (the default), all layers are written to a single file 
(`watershed_<id>.gpkg`) with three layers: `watershed`, `rivers`, and `outlets`.
With `--flowpath`, the file is `flowpath_<id>.gpkg`, with one layer, `flowpath`.

For other formats like `shp`, each layer is written to a separate file, for example 
`rivers.shp`, `outlets.shp`, and `watershed.shp`, or `flowpath.shp`.

The command lists each file as it writes it. Whether it replaces an existing
file depends on who chose the name:

- **You chose it,** with `-o`, `--id`, or the `id` column of a CSV: a file of
  that name is replaced. On Windows, close it in QGIS or ArcGIS first.
  With one file per layer, this replaces the whole set: if the new watershed is
  written without rivers or outlets, the old files for them are deleted.
- **`delineate` chose it,** for a `--point` with no `-o` or `--id`: an
  existing file is never replaced. If `watershed.gpkg` is taken, the outputs go
  in `watershed_2.gpkg`, then `watershed_3.gpkg`, and so on. With one file per
  layer, all of a run's files get the same number.

`-o` names the file, folder included, and its extension sets the format:
`-o D:/watersheds/olfusa.geojson`. With one file per layer, the watershed (or
flow path) takes the name, and the other layers go beside it, as in
`olfusa_rivers.geojson` and `olfusa_outlets.geojson`. A name with no extension
gets the `--output-format` one, or `.gpkg`. A name with a dot of its own, such
as `site_63.94`, needs `--output-format`. `-o` is for a single point; with
`--csv`, use `--output-dir`, and the ids name the files. Names and ids can't
contain `< > : " / \ | ? *`, which Windows doesn't allow in a file name.

### Environment variables

Instead of passing options to the command line, you can set environment variables. 
There are three environment variables:

- `DELINEATOR_DATA_DIR`: directory where input data files are saved
- `DELINEATOR_OUTPUT_DIR`: directory where output files will be saved
- `DELINEATOR_AUTO_DOWNLOAD`: whether to automatically download data files as 
  they are needed: `true` or `false` (also `1`/`0`, `yes`/`no`, `on`/`off`, in any
  case). Any other value turns downloads off, with a warning.

Environment variables work with the command-line interface or with 
the Python functions (`delineate()`, `trace_downstream()`, `downloader()`). Note that 
command line arguments will override environment variables, as will 
 the `DelineatorConfig` object passed to `delineate()`.

Set the three available environment variables as follows:

Mac/Linux:

```bash
export DELINEATOR_DATA_DIR=/mnt/data/delineator
export DELINEATOR_OUTPUT_DIR=/home/user/documents/watersheds
export DELINEATOR_AUTO_DOWNLOAD=false
delineate --csv outlets.csv
```

Windows CMD:

```cmd
set DELINEATOR_DATA_DIR=D:\Data\delineator
set DELINEATOR_OUTPUT_DIR=C:\Users\user\Documents\watersheds
set DELINEATOR_AUTO_DOWNLOAD=false
delineate --csv outlets.csv
```

Windows Powershell:
```powershell
$env:DELINEATOR_DATA_DIR = "D:\Data\delineator"
$env:DELINEATOR_OUTPUT_DIR = "C:\Users\user\Documents\watersheds"
$env:DELINEATOR_AUTO_DOWNLOAD = "false"
delineate --csv outlets.csv
```

## Configuration reference

When using the Python function `delineate()`, options are passed to the main
delineate function via a `DelineatorConfig` object:

```python
from delineator import delineate, DelineatorConfig

config = DelineatorConfig(
    high_res=True,
    rivers=True,
    fill=True,
    output_format="gpkg",
    output_dir="/path/to/output",
)

watershed_gdf, rivers_gdf, outlets_gdf = delineate(63.938, -21.004, config)

# Config objects are mutable - update and reuse. New values are checked
# the same way as values passed to DelineatorConfig(), and a misspelled
# option, such as config.highres, is an AttributeError.
config.rivers = False
config.outlets = False
config.output_format = "geojson"
watershed_gdf, _, _ = delineate(63.938, -21.59, config)
```

All options with their defaults:

| Option                 | Default        | Description                                                                                                                                                                                                                     |
|------------------------|----------------|---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `auto_download`        | `True`         | Automatically download missing data files on first use.                                                                                                                                                                         |
| `cache`                | `False`        | Cache the upstream-catchment queries and polygon dissolve in memory, keyed on the outlet's unit catchment. Speeds up repeated delineations with nearby outlets. See [Caching](#caching) below.                                  |
| `calc_area`            | `True`         | Calculate the watershed area in km² and add it to the output attribute table as `area_km2`.                                                                                                                                    |
| `clean`                | `True`         | Apply a small buffer/unbuffer to repair seam artifacts in the watershed polygon.                                                                                                                                                |
| `data_dir`             | system default | Directory where data files are stored and downloaded. Overrides the platform default location.                                                                                                                                  |
| `fill`                 | `True`         | Fill small interior "donut holes" caused by topological gaps in the MERIT-Hydro data. Also adds a `filled_area` attribute (km²) when `calc_area=True`. See [Filling holes](#filling-holes).                                    |
| `fill_area_max`        | `1.0`          | Maximum hole size to fill, in km². Only used when `fill=True`. Larger holes are preserved (e.g. genuine endorheic basins). **Set to `0` to fill all holes.**                                                                    |
| `high_res`             | `True`         | Refine the watershed boundary at the outlet using raster methods. More accurate but slower. Set `False` to skip (the watershed will include some area downstream of the outlet).                                                |
| `num_stream_orders`    | `4`            | Number of stream orders to include in the river network output. Higher values give a more detailed network; set ≥ 9 for all available reaches. Only used when `rivers=True`.                                                    |
| `outlets`              | `True`         | Include the requested and snapped outlet points in the output.                                                                                                                                                                  |
| `output_dir`           | `./output/`    | Directory for output files.                                                                                                                                                                                                     |
| `output_format`        | `gpkg`         | Output format: `gpkg`, `geojson`, `shp`, `kml`, or `parquet`. Parquet needs `pip install "delineator[parquet]"`.                                                                                                                |
| `rivers`               | `True`         | Include the upstream river network in the output.                                                                                                                                                                               |
| `round_coordinates`    | `True`         | Round output vertex coordinates to 6 decimal places (~10 cm near the equator). Saves disk space with minimal loss of precision.                                                                                                 |
| `search_dist`          | `5.0`          | Maximum distance in km for two searches: finding the nearest catchment if the outlet isn't inside one, and snapping the outlet to a stream. Must be more than 0 and at most 50. See [Search distance](#search-distance).       |
| `simplify`             | `False`        | Simplify output geometry using the Douglas-Peucker algorithm. Reduces file size and removes staircase artifacts from raster-origin boundaries.                                                                                  |
| `simplify_tolerance`   | `0.10`         | Douglas-Peucker tolerance in km: the maximum distance a vertex may move from its original position. Only used when `simplify=True`.                                                                                             |
| `smooth`               | `False`        | Smooth the output geometries for a more natural appearance: rivers with Catmull-Rom splines, the watershed boundary with Chaikin corner cutting. Best used together with `simplify=True`.                                       |
| `snapping`             | `True`         | Snap the provided outlet to a stream on the raster grid. Most users should keep this enabled; provided as an alternative for testing or a custom snapping routine.                                                              |
| `stream_threshold_km2` | `25.0`         | Minimum upstream drainage area (km²) for a grid cell to count as a stream when snapping the outlet. Because the outlet snaps to such a cell, this is also the smallest watershed you can delineate. See [Snapping](#snapping). |
| `verbose`              | `False`        | Print progress messages to the console.                                                                                                                                                                                         |


### Notes on select options


#### Caching

For large watersheds, most of the delineation time is spent finding the
upstream unit catchments and dissolving their polygons into a single boundary.
That result is identical for every outlet that falls in the same unit
catchment, so with `cache=True` it is computed once and reused. This makes
repeated delineations around the same location much faster — for example,
outlets near the mouth of the Rio Negro take about 8 seconds on the first call
and about 2.5 seconds afterward (the raster refinement of the area around the
outlet still runs on every call). Caching helps most for interactive use, where users
often click several points along the same river reach — the local web app
enables it by default. It will not speed up batch runs where every outlet lands in a different
unit catchment.

The cache is held in memory and keeps the results for about 32 of the most
recently delineated watersheds. Each cached watershed takes about 150 KB for
a 10,000 km² basin, and about 8 MB for one the size of the Amazon. The cache can be emptied with `delineator.clear_cache()`, although
Python may hold on to the freed memory rather than return it to the operating
system. The cache assumes the data files do not change while
your program runs; if you point the script at a different data directory
mid-session, call `clear_cache()`.


#### Filling holes

Setting `fill=True` removes small interior gaps or "donut holes" in the watershed polygon. These 
arise from slivers between unit catchments in the source data and are usually unwanted. 
The `fill_area_max` parameter (in km²) controls which holes are filled; 
larger holes representing genuine endorheic (internally draining) basins can 
be preserved by setting a threshold.

For example, the Rio Grande watershed contains a large endorheic basin between 
the main stem and the Pecos River that should probably *not* be filled, at least
for studies of surface drainage:

![Rio Grande Watershed](docs/rio_grande.jpg)

Filling holes makes the watershed polygon larger than the sum of the unit
catchments it was built from. So with `fill=True` and `calc_area=True` (both
defaults), the watershed's attributes change:

- `area_km2` is the area of the polygon as delivered, with the filled holes
  included.
- A second attribute, `filled_area`, gives the area in km² that filling added.

With `fill=False`, `area_km2` is the sum of the unit catchment areas, and the
watershed has no `filled_area` attribute. Because `filled_area` is the
difference between two separately measured areas, a watershed with no holes
may show a small value such as 0.1 km² instead of exactly 0.


#### Search distance

`search_dist` (in km, default 5) sets the limit for two different searches:

- **Finding the outlet's catchment.** If the outlet point falls just offshore,
  in an estuary, or in a gap between unit catchments, the script uses the
  nearest catchment within `search_dist`. A larger value (up to the 50 km
  maximum) may help for outlets offshore.
- **Snapping the outlet to a stream.** With `snapping=True` (the default), the
  outlet moves to the nearest stream cell (see [Snapping](#snapping)), but no
  farther than `search_dist`. If the nearest stream cell is farther away,
  `delineate()` returns `None` with a warning that gives the distance. (In a
  coastal unit catchment, it snaps to the cell with the largest drainage area
  within `search_dist` instead.) Only cells inside the outlet's unit catchment
  are considered, so the outlet never snaps into a neighboring catchment.

Because one setting controls both searches, raising it to find a catchment for
an offshore outlet also lets outlets snap farther from where you placed them.
Lowering it keeps snapped outlets close to the original point, but outlets far
from any stream will then fail.


#### Simplify

The watershed boundary inherits the staircase pattern of the underlying raster 
grid (pixel edge length ≈ 0.000833°). Setting `simplify=True` with 
`simplify_tolerance ≈ 0.05` km or higher removes this artifact and reduces file size.
The `simplify_tolerance` parameter is equivalent to the threshold for 
[Douglas-Peucker simplification](https://en.wikipedia.org/wiki/Ramer%E2%80%93Douglas%E2%80%93Peucker_algorithm).


#### Smoothing

Setting `smooth=True` rounds off the angular joints that remain after 
simplification, for output that looks more like a hand-drawn map: river 
polylines are smoothed with 
[centripetal Catmull-Rom splines](https://en.wikipedia.org/wiki/Centripetal_Catmull%E2%80%93Rom_spline) 
(the curve still passes through every input vertex), and the watershed 
boundary with 
[Chaikin corner cutting](https://en.wikipedia.org/wiki/Chaikin%27s_algorithm). 
Smoothing is applied *after* simplification and works best with 
`simplify=True`: without it, the smoothed line faithfully traces the raster 
staircase instead of removing it. Smoothing is cosmetic; it adds vertices 
and slightly cuts polygon corners, so leave it off if you need the output to 
match the source data exactly.


#### Snapping

The process of "snapping" the outlet point to a river centerline is where 
watershed delineation becomes both an art and a science. The `stream_threshold_km2` 
parameter sets the minimum upstream drainage area 
(in km²) a grid cell must have to count as a stream, i.e., a valid target for 
the outlet to snap to. Setting it too low can snap the outlet onto a minor 
channel and may not give the desired result. Setting it too high will snap the 
outlet to a large river, and you may not be able to find small watersheds.
The outlet snaps to the nearest such cell, and moves at most `search_dist` km
(see [Search distance](#search-distance)).

Because the outlet always snaps to a cell that drains more than the threshold, 
`stream_threshold_km2` is also the **minimum size of watershed** you can 
delineate. With the default of 25 km², every watershed is larger than 25 km². To 
delineate a smaller one, lower the threshold below its area. If no cell near the 
outlet drains more than the threshold, the outlet can't be snapped, and 
`delineate()` returns `None` with a warning. This happens in small headwater 
catchments when the threshold is set above 25 km², the size at which 
MERIT-Basins starts a river reach. With `snapping=False`, the threshold has no 
effect and the outlet is used as given.

**Coastal outlets** are the exception. Between the river catchments and the
sea, MERIT-Basins has *coastal* unit catchments: strips of coast, and small
islands, that drain straight to the sea along streams smaller than 25 km². No
cell in them reaches the default threshold. So in a coastal unit catchment, if
no stream cell is within `search_dist`, the outlet snaps instead to the cell
with the largest drainage area within `search_dist`, and `delineate()` logs a
warning that says how large it is. The watershed is then smaller than the
threshold, and it never has rivers, because coastal unit catchments have no
river reach.

**Inland sinks.** Where two or more rivers end in the same inland sink, such as
a dry lake in the Great Basin, MERIT-Basins has no unit catchment for the sink
itself and the slopes that drain straight into it. Since data version v4,
delineator adds one, a *sink* unit catchment, and the rivers that end in the
sink drain into it. An outlet in it snaps to the sink, and its watershed
includes every river that ends there. With `snapping=False` or a lower
`stream_threshold_km2`, an outlet on its slopes gets only the small area
above it.

![Accumulation raster](docs/accum11_screenshot2.jpg)


## Downstream flow paths

`trace_downstream()` follows the water from a point down to the sea, or to the
sink of an endorheic basin such as Lake Eyre:

```python
from delineator import trace_downstream, write_outputs

# Note the order of latitude, longitude!
path_gdf = trace_downstream(64.71072, -21.60337)

print(path_gdf["dist_km"].iloc[-1])  # km from the point to the sea
write_outputs(flowpath_gdf=path_gdf, id="nordhura")  # flowpath_nordhura.gpkg
```

In high-res mode (the default), the path starts at the point itself. It
follows the flow direction raster, one 3-arcsecond cell at a time, until it
reaches a cell on a river reach: MERIT-Basins draws its reaches through the
centers of the cells they cross. The path follows the river network from
there. In low-res mode
(`high_res=False`), it skips the raster and starts at the upstream end of the
river reach in the point's unit catchment.

The result is a GeoDataFrame with one LineString per segment, in flow order,
each drawn in the direction of flow:

| Column     | Description                                                                                                       |
|------------|-------------------------------------------------------------------------------------------------------------------|
| `type`     | `raster` for the segment traced on the flow direction raster (high-res mode only); `reach` for the river reaches. |
| `comid`    | The unit catchment of the starting point for the raster segment; the reach's COMID for reaches.                  |
| `lengthkm` | Length of the segment, in km. The first reach starts where the raster segment joins it, partway down.            |
| `dist_km`  | Distance along the path from the start to the downstream end of the segment, in km.                               |
| `uparea`   | Drainage area at the downstream end of the segment, in km².                                                       |
| `sorder`   | Strahler stream order of the reach. Empty for the raster segment.                                                 |

The options in `DelineatorConfig` that apply are `high_res`, `search_dist`,
`simplify`, `simplify_tolerance`, `smooth`, `round_coordinates`, and those for
the data files. A point just offshore starts at the nearest land cell within
`search_dist`. Where the water reaches the sea before it reaches a river, as it
does on many coastal slopes, the raster segment is the only row. Like
`delineate()`, `trace_downstream()` logs a warning and returns `None` when it
can't trace a path.

As on Global Watersheds, a flow path is an alternative to a watershed, not
an addition. In the [web app](#interactive-local-web-app), switch the task at
the top of the page to **🌊 Downstream - Trace flow path** (or press D) and
click the map. From the command line, `delineate --flowpath` traces the flow
path from each point instead of delineating its watershed. Either way, the
path starts at the point itself; if the point's own cell is on a river reach,
it starts at that cell's center, on the reach.


## Building blocks (provisional)

`delineate()` runs several steps and returns one dissolved watershed. The
module `delineator.building_blocks` offers those steps as separate functions,
for programs that need the pieces, such as a watershed's unit catchments one
by one:

```python
from delineator.building_blocks import (
    find_unit_catchment, upstream_catchments, unit_catchments, river_reaches, split_catchment)

comid = find_unit_catchment(64.71072, -21.60337)   # 27000798
comids = upstream_catchments(comid)                # comid first, then those upstream
catchments = unit_catchments(comids)               # comid, area_km2, nextdown, geometry
reaches = river_reaches(comids)                    # comid, lengthkm, uparea, sorder, nextdownid, geometry
split = split_catchment(comid, 64.71072, -21.60337)
split.polygon, split.lat, split.lng, split.on_mainstem
```

| Function                                | Returns                                                                                                                                                     |
|-----------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `find_unit_catchment(lat, lng)`         | The COMID of the unit catchment containing the point (or the nearest within `search_dist`), or `None`.                                                      |
| `upstream_catchments(comid)`            | The COMIDs of the unit catchment and every one upstream of it, `comid` first.                                                                               |
| `unit_catchments(comids)`               | A GeoDataFrame of the unit catchments, in the order given.                                                                                                  |
| `river_reaches(comids)`                 | A GeoDataFrame of their river reaches. Coastal and sink catchments have none. Each line starts at its downstream end.                                       |
| `split_catchment(comid, lat, lng)`      | The part of the unit catchment upstream of the outlet, the snapped outlet, and `on_mainstem`: whether the unit catchments upstream drain to it. Or `None`.   |
| `polygon_area_km2(geom)`                | The area of a polygon in km², measured as `delineate()` does.                                                                                               |
| `close_holes(geom, area_max_km2)`       | The polygon with holes of `area_max_km2` or smaller filled.                                                                                                 |

Each function takes an optional `DelineatorConfig` as its last argument, for
the data directory and, in `split_catchment()`, the snapping options. Unlike
`delineate()`, they raise on bad input: `ValueError` for coordinates out of
range or a COMID that is not in the data, and `FileNotFoundError` for a data
file that is missing and can't be downloaded. A result that does not exist,
such as a point over the ocean or an outlet that can't be snapped, is `None`,
with a warning logged.

These functions are **provisional**: they may change in a minor release, with
a note in the [changelog](CHANGELOG.md). Pin `delineator` to a minor version
(for example `delineator>=3.1,<3.2`) if you depend on them.


## Data files

The `delineator` package comes bundled with data for Iceland. Beyond this, 
you will need data files for other regions. 
The globe is divided into 65 **megabasins** (integer IDs 11–86; data for 
Greenland, megabasin 91, has been omitted from this package):

![Megabasins map](docs/megabasins.jpg)

The frames mark megabasins made up of small, scattered islands. Megabasin 35 crosses
the 180° meridian, so its eastern tip is at the left edge of the map. Greenland is in gray.

Five of the framed megabasins are not part of MERIT-Basins:

| ID | Islands |
|----|---------|
| 19 | Indian Ocean: Réunion, Mauritius, Seychelles, Maldives, Kerguelen, and others |
| 39 | Arctic Ocean: Wiese Island, and Henrietta and Jeannette in the De Long Islands |
| 58 | Hawaii |
| 59 | Pacific Ocean: Samoa, Tonga, the Cook Islands, French Polynesia, Easter Island, the Chatham Islands, Fiji's easternmost islands, and others |
| 69 | Atlantic Ocean: Azores, Cape Verde, Bermuda, Saint Helena, South Georgia, and others |

MERIT-Basins has no data for them, so their unit catchments and rivers were made for
`delineator` from MERIT Hydro, in the same way. Most streams on these islands drain
less than 25 km², the default stream threshold, so for a small stream, set a lower
one, such as `stream_threshold_km2=2`. Otherwise the outlet snaps to a larger stream
nearby, or isn't found.

Each megabasin requires four data files (vector catchments, vector rivers, 
flow-direction raster, accumulation raster). These download automatically 
on first use and are saved in your system's default data directory:

- **Windows:** `C:\Users\<username>\AppData\Local\delineator`
- **Linux:** `~/.local/share/delineator`
- **macOS:** `~/Library/Application Support/delineator`

To pre-download data for a region:
```bash
delineator_download --basin 62    # e.g. basin 62 = Amazon
delineator_dir                    # show the data directory location
```

The data files are hosted on Source Cooperative. You can also download them
manually by visiting
[https://source.coop/mghydro/delineator](https://source.coop/mghydro/delineator).

Some regional datasets are up to 3 GB, so pre-downloading is recommended for 
large basins.

Override the default data directory with an environment variable:
```bash
# macOS/Linux
export DELINEATOR_DATA_DIR=~/gis/delineator_data

# Windows
set DELINEATOR_DATA_DIR=D:\GIS\delineator_data
```


## Always review your results!

**No automated watershed delineation software can replace human judgment. 
Visually inspect every watershed you create with this package. 
There is no guarantee the output is correct.**

The good news is that many mistakes can be fixed by slightly adjusting the outlet coordinates 
and re-running. An experienced analyst can usually identify and resolve problems 
quickly, especially with an interactive map display.

### Where delineation is most likely to fail

Certain landscapes are inherently challenging for any automated tool:

- **Flat terrain** — where flow direction is ambiguous. Examples: Florida, 
  the Netherlands, the Ganges-Brahmaputra Delta.
- **Arid and semi-arid areas** — where channels are sparse or ephemeral. 
  Examples: North Africa, Central China, the American Southwest.
- **Frozen environments** — glaciers, tundra, and permafrost. Examples: Iceland,
   Greenland, northern Canada, northern Russia.
- **Karst and highly permeable terrain** — where surface drainage boundaries are
   poorly defined because water moves through the subsurface. Examples: the 
   Yucatán Peninsula, parts of the Deschutes basin in Oregon, the Karst Plateau 
   along the Italy–Slovenia border.
- **Urban areas** — where impervious surfaces, curbs, storm sewers, and drains 
  alter or override natural flow paths.
- **Heavily engineered basins** — irrigation canals, inter-basin transfers, and 
pipelines can reroute water in ways that no terrain-based algorithm can detect.

### Easternmost Russia, past the 180° meridian

Megabasin 35 continues past the 180° meridian, to 169° W. Give longitudes
between -180 and 180 as usual, for example -175 in Chukotka. A watershed that
crosses the meridian is not cut in two. It stays in one piece on the side of the
outlet, so some of its longitudes are past 180 or -180. (KML doesn't allow that,
so KML files have it in two parts.)

If you keep the data files in your own folder, download the ones for megabasin 35
again if they are older than data version v5. The older rasters end at 180°, and
have gaps on some islands and coasts in 12 other megabasins too (see the
[changelog](CHANGELOG.md)). For an outlet that the rasters don't cover,
`delineate()` logs a warning and works as with `high_res=False`: the watershed
includes the whole unit catchment of the outlet, even the part downstream of it.

### The most common error: incorrect pour point snapping

Even in well-behaved terrain, the most frequent source of error is pour point 
snapping, where the outlet is snapped to the wrong river reach, often a nearby 
tributary. This produces a watershed on a completely different branch of the 
river network. Such errors are not correlated with watershed size or geography 
and can be subtle if you are not looking carefully.

If the result looks wrong, try nudging the outlet coordinates toward the river 
centerline and re-running. The interactive map is useful for this kind of 
iterative review.

### Areas with no data

There are no data for Greenland, Antarctica, Niue, and many islets, all of them
smaller than 3 km². For outlet points in these areas, `delineate()` logs a
warning and returns `None`.


## Interactive local web app

New! Added in version 2.1.1. Spin up a local web-based point-and-click 
watershed delineation service similar to [Global Watersheds](https://mghydro.com/watersheds).

After installing the `delineator` package, run the following command:

```bash
delineator_serve
```
Open your web browser and visit [http://localhost:5000](http://localhost:5000).

The web app enables the [`cache`](#caching) option by default, so repeated 
clicks along the same river are much faster than the first.

The first click in a region outside Iceland downloads that region's data
files, which can take a few minutes. The status bar at the top of the page
shows each file as it downloads, with the MB received so far.

As on Global Watersheds, each click does one of two tasks, chosen at the top
of the page: **🛁 Upstream - Delineate watershed** or **🌊 Downstream - Trace
flow path**. The keys U or W, and D or F, switch between them. A
[flow path](#downstream-flow-paths) starts at the point you click and follows
the water to the sea or an inland sink; the info panel gives its length and
the number of river reaches.

If you want to save the geodata, click the little buttons at the bottom right 
to save the geodata to a file as GeoJSON. 

![Interactive web app](docs/webapp.png)


## Algorithm

`delineator` combines three techniques to achieve speed and low memory use
compared to traditional raster watershed delineation methods:

1. **Hybrid raster/vector approach**: vector unit catchments handle the bulk of 
  the upstream area; raster methods refine only the home catchment 
  around the outlet.
2. **Hierarchical Spatial Aggregation**: pre-computed nested catchments at five 
  size levels (L0–L4) minimize the number of polygons that must be dissolved at 
  runtime.
3. **SQLite-backed geodata**: vector data is stored in relational SQLite 
  databases with spatial indexes, enabling fast SQL lookups rather than loading 
  entire datasets into memory.

![Method diagram](docs/method.jpg)

The nested catchments at the southern end of Madagascar illustrate the 
aggregation levels:

![Nested basins](docs/nested_basins.jpg)

For a more detailed description, see the manuscript: [Fast, accurate watershed delineation
with a hybrid of raster and vector methods](https://mghydro.com/pages/Heberger_delineation_2025.pdf).


## Citation

If you use `delineator` in your research, please cite the project 
homepage, this GitHub repository. Here's a BibTeX entry:

```bibtex
@software{delineator,
  author    = {Matthew Heberger},
  title     = {delineator: Global Watershed Delineation with Python},
  year      = {2026},
  publisher = {GitHub},
  version   = {3.0.0},
  url       = {https://github.com/mheberger/delineator}
}
```

Please also cite the data sources, MERIT Hydro and MERIT-Basins. The
references are in [LICENSE-DATA](LICENSE-DATA).

## License

The `delineator` code is released under the [MIT License](LICENSE).

The data files have a different license. The bundled Iceland data, and the
files `delineator` downloads for other regions, are derived from MERIT Hydro
and MERIT-Basins. They are released under
[CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). You
may use, share and adapt them for non-commercial purposes, as long as you
credit the sources. If you share an adapted version, you must release it
under the same license. That includes the watershed and river files that
`delineator` writes.

MERIT Hydro is dual-licensed under CC BY-NC 4.0 and ODbL 1.0, and the data
files use it under CC BY-NC 4.0. MERIT-Basins is licensed under CC BY-NC-SA
4.0 only. It has no commercial option, so neither do the data files.
[LICENSE-DATA](LICENSE-DATA) lists the sources, the changes made to them, and
how to cite them.

## Contributing

This project is open source and welcomes contributions. If you have comments 
or suggestions, please open an issue or send the author an email.
