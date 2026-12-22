# Vector Data Processing for `delineator`

Here is a description of the data management pipeline I used for the vector 
data for `delineator`. This is for the MERIT-Basins unit catchments and rivers

1. Download MERIT-Basins data

Get the shapefiles from: https://www.reachhydro.org/home/params/merit-basins
   There is a link on the site to a Google Drive folder. Get the "bugfix" files and the 
   coastal catchments:
   
   - MERIT-Basins hydrography (based on MERIT-Hydro v0.7/v1.0_bugfix1
     - rivers
     - unit catchments
   
   - Coastal Hillslopes (below 25 km2 channelization threshold)

The files are divided into "Pfafstetter Level 2" basins. I refere to these as
"megabasins." There are 61 megabasins, numbered 11 to 91. I am not carrying forward
basin 91, Greenland, as the file is huge and it does not describe realistic 
watersheds as Greenland is mostly ice-covered.

2. Add projection files

Some of the downloaded shapefiles from MERIT-Basins are missing `.prj` files. 
Run the sript `add_prj.py` to add these where needed. All the files are in
CRS 4326, the standard geographic coordinate reference system using latitude
and longitude coordinates.

3. Fix Geometries

Based on my previous experience working with these datasets, I recall that they
have some issues, the main one being with "bow-tie" polygons. I verified that 
this is still an issue with the 'bugfix' shapefiles with this script, created
with the help of Claude.ai: `shapefile_check.py` 

A reliable way to fix these is with QGIS's "Fix Geometries" tool. I used a 
Python script to batch process the shapefiles: `qgis_fix_shapefiles.py`

After this step, the files still have some issues with ring orientation, 
where the polyon boundary is counter-clockwise when it's supposed to be clockwise,
but this is an ESRI convention, and does not matter for our use case, which 
is to put the data into a spatialite-enabled sql database. 

4. Create catchment boundaries and load to spatialite databases

The script `aggregate_basins.py` does a lot of heavy lifting here. For each
set of megabasin files, it creates a spatialite-enabled sqlite database 
`basins##.db`. Then we load in the unit catchment geometries into this database
as `l0_basins` for Level 0. Next, we create the larger catchment boundaries, 
Levels 1 to 4, calling the functions in `consolidate.py` which I developed for 
a previous project.

Then append the coastal catchments (the "coastal hillslopes") to `l0_basins`
with `append_coastal_catchments.py` (67,901 in all; megabasin 49 has none).
They drain straight to the sea, so they are not part of Levels 1 to 4, and they
have no river reach. Without them, a point in one of these areas fell outside
every unit catchment.

Finally, fill the gaps at inland sinks. Where two or more reaches end in the
same inland sink, MERIT-Basins has no unit catchment for the sink cell and the
slopes that drain straight into it. `find_catchment_gaps.py` finds every land
pixel that no unit catchment covers, follows the flow directions to see where
each drains, and writes the groups to a GeoPackage for review in QGIS. Almost
all of it is slivers of a few pixels along catchment and megabasin edges; the
groups that matter end in an inland sink with reaches flowing in.
`append_sink_catchments.py` adds each of those to `l0_basins` as a *sink
catchment* (COMID `NN8xxxxx`, `nextdown` 0) and points the catchments of the
reaches that end in the sink at it, so that the whole closed basin drains to a
single catchment. A few small closed basins with no reach at all were gaps too,
and get a sink catchment of their own. In all, 4,899 sink catchments were added
in 42 megabasins (16 of them closed basins with no reach), and 10,065
catchments were re-pointed at them. Sink catchments are not part of Levels 1
to 4 either. This must run after the coastal catchments are appended, so that
the coastal hillslopes don't show up as gaps.

5. Load the rivers to a spatialite database with `make_sqlite_rivers.py`

In megabasin 35, the areas of the catchments that cross the 180° meridian came
out far too large, up to hundreds of thousands of km². Two corrections are
needed, in this order:

   - In `basins35.db`, set `area_km2` to the ellipsoidal area (WGS84, km²) for
     the polygons that cross 180°, in all five levels: 100 polygons in
     `l0_basins`, and 91, 86, 20 and 3 in `l1_basins` to `l4_basins`. I did
     this in QGIS.
   - In `rivers35.db`, run `fix_uparea_past_180.py`. It recomputes `uparea` from
     the corrected `basins35.db` for the 306 reaches at and below the meridian.

Use the two corrected files together. With only one of them, some high-res
areas near 180° come out far too large.

6. Load the megabasins to a spatialite database with `make_megabasins_db.py`,
then extend the outlines to cover the coastal catchments with
`extend_megabasins_with_coastal.py`. Most of them lie outside the original
outlines. The bundled `megabasins.db` was then edited by hand (December
2026), to remove the overlaps between neighbouring outlines and the holes
left in them; see the script's notes. The rasters are masked to the catchments in
`0_raster/mask_rasters.py`, which must also run after the coastal catchments
are appended.

7. Create extra database indices with `create_merit_sqlite_indexes.py`

This step was kind of a workaround to overcome a limitation with geopandas.
We can't set the field `comid` in the table `l0_basins` to be a primary key,
because then it won't get read in properly by geopandas. So we create a 
secondary index on the field for faster lookups.

8. Make the SHA-256 hashes for the files

These are needed for two reasons. First, they are used by the `pooch` package
to download the files and verify their integrity. Second, any user can use 
this information to verify the integrity of the files, i.e. there were no 
problems with the download and they have not been tampered with.

9. Create some basic visualizations with `illustrate_basins.py`

This was just to get a sense of the data and how the different aggregation 
levels look. Ultimately, not very satisfying; I preferred to make a map in 
QGIS, where I could adjust the lines, colors, etc.

## Megabasins that MERIT-Basins doesn't have

MERIT-Basins leaves out Hawaii and many islands far from the continents, such as the
Azores, Samoa and Tahiti, although MERIT Hydro covers them. `2_catchments/build_megabasin.py`
derives the reaches and unit catchments from the MERIT Hydro rasters instead, with
MERIT-Basins' conventions, and writes the same databases as steps 4 to 7. Run on
Iceland, it finds all 1,973 reaches of MERIT-Basins, with the same outlets. Where the
two differ, it is by a few cells at the headwaters, and by 14 extra reaches that
drain barely more than 25 km².

Hawaii is megabasin 58 (December 2026): 264 reaches and 1,339 coastal catchments. It
covers the main islands, and Nihoa and Necker, but not the atolls farther
northwest. To build it, with its tiles listed in `0_raster/basins_tiles.csv`:

```powershell
.venv\Scripts\python.exe data_mgmt\0_raster\merge_rasters.py accum C:\path\to\accum_tiles C:\path\to\merged --basin 58
.venv\Scripts\python.exe data_mgmt\0_raster\merge_rasters.py flowdir C:\path\to\fdir_tiles C:\path\to\merged --basin 58
.venv\Scripts\python.exe data_mgmt\2_catchments\build_megabasin.py 58 C:\path\to\merged C:\path\to\new --spatialite-dir "C:\Program Files\QGIS 3.44.12\bin"
.venv\Scripts\python.exe data_mgmt\0_raster\mask_rasters.py C:\path\to\merged C:\path\to\new --basins-dir C:\path\to\new --megabasins C:\path\to\new\megabasins.db --basin 58
```

The last folder then holds the four data files, a copy of `megabasins.db` with the
new outline, and `megabasin58_review.gpkg` to look at in QGIS. To put a new megabasin
into the package, as was done for these, copy that `megabasins.db` over the bundled one,
add the ID to `constants.VALID_MEGABASINS` and the four files to `constants.HASHES`, and
upload the files.

The other islands are in four more megabasins, one for each ocean (December 2026):

| ID | Ocean | Land | Reaches | Coastal catchments |
|----|-------|------|---------|--------------------|
| 19 | Indian | 13,918 km² | 147 | 2,954 |
| 39 | Arctic | 259 km² | 2 | 38 |
| 59 | Pacific | 11,707 km² | 70 | 3,817, and 1 sink catchment |
| 69 | Atlantic | 11,011 km² | 56 | 2,119 |

They were built one after the other with the same commands, in the order 39, 19, 69, 59,
with `--megabasins` set to the `megabasins.db` of the one before. Three things differ:

- Megabasin 59 is stored with longitudes past 180, like 35. Its tiles were shifted with
  `shift_rasters_360.py` and renamed (`s20w150` is `s20e210`).
- It was built with `--crossing 180`, which gives it the drainage basins in Fiji that
  cross the meridian, and takes them out of megabasin 55's outline.
- The islands were found by comparing the flow direction tiles with the outlines in
  `megabasins.db`. Groups with an island of at least 1 km², more than 30 km from any
  megabasin, were included (and all of those east of Fiji). The islets left out are at
  most 2.7 km². MERIT Hydro has no tile for Niue.
