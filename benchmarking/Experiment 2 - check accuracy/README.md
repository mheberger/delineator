# Experiment 2 - Checking the accuracy of delineator

This experiment was to determine whether the watersheds created with 
`delineator` are reasonable and accurate, i.e. whether the boundaries are true, 
by comparing them to US Geological Survey watershed boundaries for river gaging
stations in the continental United States. 

In one sense, this experiment is a test of the MERIT-Hydro dataset, which has a
relatively coarse resolution (~90 m) compared to publicly-available US datasets
like the 10 m resolution National Elevation Dataset.


## Sampling

First, I created a set of outlet points by sampling 120 gages from the catalog
of USGS gaging stations. (Why n = 120? First I sampled 100 points from the 
Federal Priorities Streamgage dataset, reasoning that gages that are currently
operating are more likely to have updated watershed boundaries, compared to 
historical gages. I later realized there were no west coast stations in 
CA, ID, OR, NV, and WA. So I drew 20 more samples so the western region would be included.) 

I did stratified sampling, to ensure that I got samples from across
the range of watershed sizes.

First step was to get a list of all of the active gages. I obtained this 
from: https://water.usgs.gov/networks/fps/

This is a list of 4,356 "federal priority stream gages"
and it has a field saying whether the gage is active or not. 
I downloaded this table, and saved it as: `FPS_States_and_Territories.xlsx`.

To delineate the watersheds for these gages, I needed their latitude
and longitude coordinates. As these were not in the FPS table, I got
them from a different data source and did a table join to look up
the coordinates for my sample gages. 

The gage metadata came from the page:
https://water.usgs.gov/GIS/metadata/usgswrd/XML/streamgages.xml#stdorder

I downloaded the file: https://water.usgs.gov/GIS/dsdl/USGS_Streamgages-NHD_Locations_GEODB.zip

This is an ESRI Geodatabase file, `.mdb` I saved the database table as a CSV, 
which stripped the geometry data. 
We don't need the geomerty because the attribute table contains the lat, lng coordinates of the point, 
which is sufficient. I saved a table of my 120 samples as: `samples_tbl.csv`

The manuscript map was created with QGIS in `expt2_sample_locations_MAP.qgz`.

![Map of sampled USGS gages for benchmarking experiment 2](expt2_MAP.jpg)

## USGS Watersheds

To get the "official" watersheds for the gages, according to the USGS, I used
the  Hydro Network-Linked Data Index (NLDI) API with the script 
`get_gage_wsheds_nldi.py`. 


## ESRI watersheds

Then, I created an account with ESRI to use ArcGISOnline. Using their online
map interface, I uploaded a .csv of my sample gages, which includes fields for latitude
and longitude. I followed the instructions for using the "Create Watersheds" 
tool:

https://doc.arcgis.com/en/arcgis-online/analyze/create-watersheds-mv.htm

I downloaded the results as a shapefile. My initial efforts at performing
geoprocessing operations with these data (to find the intersection and union with 
USGS watersheds) in QGIS failed. This was overcome by running the QGIS's 
"Fix Geometries" tool on the shapefiles. 

## Comparison Metric

Initially, I used QGIS to calculate the area of each watershed polygon, in square 
kilometers. These results are in `AREA Comparison.xlsx`. 

However, I realized that comparing areas is a poor indicator of 
similarity for two watersheds. Two watersheds may have similar areas but
be totally nonoverlapping. After some research on this, I discovered that there
are several methods for comparing polygons, which go by a variety of names: 
Coefficient of Areal Correspondance (older geography texts), Jaccard Index 
(common in French-language publications), and the Intersection over Union 
(popular in machine learning). I initially calculated this via a manual process
in QGIS and Excel. When I prepared the manuscript, I revisited this step, 
to make the workflow more repeatable, I calculated the CAC in Python. 
This Python function for this is in `compare_watersheds.py`

## Results

I analyzed the results by calculating the area for the watersheds and the 
CAC to compare watersheds created by delineator and ESRI. 

I used the following files to analyze the results:

- `expt2_MAP.qgz` - I used this map to visualize the results of this experiment, 
by mapping the watershed boundaries. The Python script `qgis_map_each_watershed.py`
zooms to every watershed and then outputs the map as a JPG image. Scrolling
through the maps allows one to quickly review the results. 

![expt2_MAP.jpg](expt2_MAP.jpg)

- `AREA Comparison.xlsx` - Scatterplot of the delineated watershed areas, 
comparing delineator with ESRI. 

![scatterplot.png](scatterplot.png)

- `make_histogram.m` - Made the histogram of the version 1 CACs. Superseded by
  `py/make_figure.py` (see below).

![expt2_histogram.png](expt2_histogram.png)

## Re-run with delineator 3.0 (December 2026)

The original delineator watersheds (in Dropbox, `watersheds/mine`) were made
with version 1: v1.0 in April 2023 for the first 100 gages, v1.3 in February
2025 for the 20 West Coast gages. They were not made with default settings.
Version 1's experimental `MATCH_AREAS` option was on, which moved an outlet to
a nearby reach whose upstream area matched the gage's reported drainage area.
That option no longer exists, and ESRI's tool had no area information, so
the comparison in the manuscript now uses delineator 3.0 with its default
settings.

- `py/rerun_v3.py` delineates the 120 gages with the current package (v4 data,
  default settings except `rivers` and `outlets`, which don't change the
  polygon). It writes the watersheds to Dropbox, `watersheds/delineator_v3`,
  and the CACs for v3, v1 and ESRI to `results/cacs_v3.csv`. The whole run
  takes under a minute.
- `py/make_figure.py` draws the manuscript's histogram from that file, in
  `figures/expt2_cac_histogram.{pdf,png,txt}`.

Results: mean CAC 0.922 (v1: 0.919), median 0.970 (v1: 0.971). Five gages
changed by more than 0.01:

- **Improved:** Marshyhope Creek (01488500) went from 0.007 to 0.874, and Big
  Sunflower River (07288500) from 0.090 to 0.479. In version 1, area matching
  had moved both outlets to the wrong river.
- **Worse:** Poplar River (06178000) went from 0.568 to 0.203, Tomichi Creek
  (09115500) from 0.985 to 0.599, and Tangipahoa River (07375300) from 0.968 to
  0.788. Each gage is near a confluence, and its coordinates fall inside the
  unit catchment of the neighbouring reach, in the raw MERIT-Basins polygons
  too. Version 3 snaps only within that catchment, so the outlet lands on the
  wrong reach. Version 1's area matching had corrected these.

### Vector-only baseline (December 2026)

To measure the area bias of a pure vector method on the same data,
`py/rerun_vector.py` delineates the 120 gages again with `high_res=False`. It
skips the raster split and returns the whole home unit catchment plus
everything upstream. It writes the watersheds to Dropbox,
`watersheds/delineator_v3_vector`, and the CACs and areas to
`results/cacs_vector.csv`, with the hybrid (v3) results alongside for
comparison. The whole run takes about 30 seconds.

Results:

- No vector watershed was smaller than the hybrid one for the same gage (two
  were equal). The median excess was 15.5 km² (0.67%), the largest 172.6 km².
- The excess matters most for small watersheds. For the smallest fifth of the
  gages (51 to 443 km²), the median excess was 7.0%. Three vector watersheds
  were 57 to 96% larger than the hybrid ones: Marshyhope Creek (01488500),
  Shell Creek (06278300) and Little Neshaminy Creek (01464907).
- Against the USGS reference (119 gages, leaving out Smoke Creek): median area
  bias +1.37% for vector, −0.05% for hybrid; median CAC 0.956 for vector,
  0.970 for hybrid. Vector scored higher for 36 gages, by a median of only
  0.0006, and lower for 81, by up to 0.44.

## Conclusion

The results were slightly surprising to me. I quickly realized that ESRI's
methods must be based on USGS data. Often 
the results are a near-perfect match with the USGS' official 
watershed boundaries. 

However, sometimes, the ESRI results were quite poor. I realized
that this was usually because the pour point had been snapped
to the wrong stream. So this problem is probably fixable, by 
adjusting the outlet coordinates and re-running the delineation.  

So this created a bit of a quandary. Do I iterate, perform what
I call "human in the loop" delineation for each point? This can be
done by nudging the outlet location slightly and trying again. We could 
also try adjusting the **search distance** , defined by ESRI as 
"the maximum allowed distance to move the location of an input pour point."
 Or do I just accept the initial results? I decided to do the latter. 
 Partly because I did not want to spend days on this little experiment. 
 But also because the experiment was designed to test
the software's accuracy, and the pour point snapping algorithm is a part
of the overall delineation process. 

Where ESRI's pour point snapping was good, their results were usually very 
good, with CAC > 0.95 in many cases. This is not unexpected, as delineator's
input data has coarser resolution and therefore lower accuracy. While MERIT-Hydro 
has global coverage, its resolution (90 m) is much less than the USGS National Elevation 
 Dataset (10 m).
 
