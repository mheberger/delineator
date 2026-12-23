# Experiment 2 - Checking the accuracy of delineator

This experiment was to determine whether the watersheds created with 
`delineator` are reasonable and accurate, i.e. whether the boundaries are true, 
by comparing them to US Geological Survey watershed boundaries for river gaging
stations in the continental United States. 

In one sense, this experiment is a test of the MERIT-Hydro dataset, which has a
relatively coarse resolution (~90 m) compared to publicly-available US datasets
like the 10 m resolution National Elevation Dataset.


## Sampling

In brief, as reported in the manuscript: I selected 120 USGS gages in the
conterminous United States in two stages. First, I drew 100 gages from the
2,657 active gages in the USGS Federal Priority Streamgage network with a
reported drainage area, 20 from each quintile of drainage area. The network's
table gives no drainage area for most gages in California, Idaho, Nevada,
Oregon and Washington (449 of 460), so this sample contained none in those
states. I then drew 20 more from the 882 active USGS gages in those states with
a drainage area over 50 square miles (130 km²), 4 from each quintile. The
drainage areas of the sampled gages range from 51 to 1.3 million km². I
downloaded the reference watersheds from the NLDI and reviewed them visually
in QGIS over a topographic map. I then delineated a watershed for each gage
from its reported latitude and longitude, with delineator 3.0 and with ESRI's
tool, using each tool's default settings. I did not move any outlet or repeat
any delineation.

The details follow.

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

The NLDI assembles each gage's drainage basin from the NHDPlus Version 2
catchments upstream of the gage. These catchments were derived from 30 m
elevation data, with the national stream network burned in, so they are
generally more accurate than boundaries derived from 90 m data. They are not
perfect: by default, the service returns a simplified polygon and does not
split the catchment containing the gage, so a reference basin may extend a
little downstream of the gage.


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

I used the tool's default settings. For every gage, it used 30 m data derived
from the National Elevation Dataset (NED) and processed by ESRI. With the
default search distance, the tool computes its own distance for snapping the
outlet.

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

### Results by gage (December 2026)

The manuscript summarizes these results; the details are here. The numbers
come from `results/cacs_v3.csv` (delineator 3.0 and ESRI, against the USGS
reference).

- **Overall:** mean CAC 0.92 for delineator and 0.84 for ESRI, but median 0.97
  and 0.99, because the two tools fail in different ways. Across all 120 gages,
  78% of delineator's watersheds and 80% of ESRI's had CAC > 0.9. ESRI scored
  higher than delineator on 102 of the 120.
- **ESRI's snapping errors:** for 15 gages, ESRI's tool snapped the outlet to
  the wrong place and returned a spurious watershed, often on a nearby
  tributary (CAC < 0.1, Smoke Creek not counted): 01092000, 03072655,
  03086000, 03410500, 05060000, 06120500, 06336000, 06856600, 06906500,
  07086000, 07242000, 08176900, 09115500, 09519800 and 11303000. For one more,
  Watauga River near Sugar Grove, NC (03479000), it returned a watershed 62%
  smaller than the reference (CAC 0.38). These errors were more common for large
  watersheds: 7 of the 24 gages in the largest quintile (over 9,600 km²),
  against 8 of the other 95 (Fisher's exact test, p = 0.01). For the other
  104, ESRI's watersheds were very accurate: 92% had CAC > 0.9. This is to be
  expected: ESRI's tool used 30 m data, finer than MERIT-Hydro's 90 m grid,
  and these data share a source with the reference boundaries. Both are
  derived from the 30 m NED, and ESRI describes its US data as derived from
  NHDPlusV2.1, the dataset from which the NLDI assembles the reference basins.
- **delineator on the wrong reach:** none of delineator's watersheds was
  spurious for a gage with a valid reference. Its outlet landed on the wrong
  reach for three gages, each near a confluence, where the gage's coordinates
  fell inside the unit catchment of the neighbouring reach (see the re-run
  section above). The gage lay 0.3 to 1.0 km from the reach that matched its
  drainage area. On the Poplar River, Montana (06178000), the outlet snapped to
  a tributary joining just below the gage (CAC 0.20); on Tomichi Creek,
  Colorado (09115500), to one branch above a confluence just upstream of the
  gage (0.60); and on the Tangipahoa River, Louisiana (07375300), to the reach
  below a tributary that enters downstream of the gage (0.79).
- **Differences in the drainage network:** delineator's other low scores came
  from differences between MERIT-Hydro's drainage network and the reference.
  The largest were in very flat terrain, such as the Big Sunflower River in the
  Mississippi Delta (07288500, CAC 0.48), and in six basins in the northern
  Great Plains, the Snake River Plain and the Pecos River basin, where
  delineator's watersheds were 8 to 52% larger than the reference and ESRI's
  tool also scored lower (0.74 to 0.95):

| Gage | Name | delineator CAC | ESRI CAC | delineator area vs. reference |
|---|---|---|---|---|
| 05122000 | Souris River near Bantry, ND | 0.81 | 0.74 | +7.5% |
| 06478000 | James River near Mitchell, SD | 0.85 | 0.95 | +15.5% |
| 06481000 | Big Sioux River near Dell Rapids, SD | 0.71 | 0.87 | +27.4% |
| 08407500 | Pecos River at Red Bluff, NM | 0.85 | 0.93 | +16.6% |
| 13087995 | Snake River at Milner, ID | 0.84 | 0.86 | +18.7% |
| 13152500 | Malad River near Gooding, ID | 0.66 | 0.83 | +52.2% |

- **Smoke Creek, Nevada (10353800):** neither tool agreed with the reference,
  which covers 6 km², although the gage's reported drainage area is 130 km²;
  the reference itself appears to be wrong. Both tools score CAC = 0.01.
- **Area error:** where both tools found the correct river, the median
  absolute error in watershed area was 0.8% for delineator and 0.2% for ESRI.
- **Wrong river:** delineator's outlet landed on the wrong river less often
  than ESRI's: 3 against 16 of the 119 gages with a valid reference.

### Check with delineator 3.1.0 (December 2026)

On 23 December 2026, I delineated the 120 gages again with delineator 3.1.0 and
the v5 data, with the settings of `py/rerun_v3.py` and `py/rerun_vector.py`,
and compared the watersheds with those from 3.0.0. The results above still
hold:

- **Hybrid:** every outlet snapped to the same place, and 118 of the 120
  watersheds were identical. The other two differ by less than 0.02 km²: 0.014
  km² of 102,672 km² for gage 07331600, and 0.007 km² of 63,546 km² for gage
  06856600. No CAC changed by more than 2e-7.
- **Vector-only:** all 120 watershed areas were the same.

The files in `results/` are still those from 3.0.0.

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
has global coverage, its resolution (90 m) is much coarser than the 30 m data,
derived from the USGS National Elevation Dataset, that ESRI's tool used.
 
