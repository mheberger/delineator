# Benchmarking Experiment 4: Testing the effect of raster file size on watershed delineation speed

In this experiment, we test the effect of the input file size on delineation 
speed, while holding the watershed roughly constant.

For this, we need to find arbitrary outlet points with a given upstream area. 

I chose an upstream accumulation of 10 million pixels. This is equivalent to 
around 86,000 km² near the equator, although the area varies with latitude.
So we are not holding the area constant, but rather the number of upstream grid cells. 

To find the outlet location that corresponds to a 10 million pixel watersheds, 
I used the Matlab script `find_outlets_with_10M_upstream_pixels.m`. I used this 
to search for an outlet in each of the 61 major drainage basins, or megabasins. 
`find_outlets_with_10M_upstream_pixels.py` is a Python port of it (December 2026). 
It reads delineator's v4 accumulation rasters and also writes each outlet's number 
of upstream cells (`upstream_cells`). It finds the same 46 cells as the Matlab script. 
Its output is `expt4_outlets_upstream_cells.csv`; `expt4_outlets.csv` is the Matlab 
script's output, kept as the benchmark used it.

The scripts open the flow accumulation georasters as a matrix, and searches for
 a pixel with the value 10e6, and determines its lat, lng coordinates. 
However, there is not always a cell with an accumulation of exactly 10M upstream cells, 
so the script lookes for a cell that exceeds 10M by as little as possible. In some 
smaller basins, there are no watersheds this large, so they are  excluded from this experiment. 
We ended up finding outlets in 47 of the 61 basins. 

I then delineated the watersheds and timed the delineation using the Python 
scripts in this folder. The results were compiled and analyzed in the 
Excel workbook `Benchmarking Results.xlsx`. 

The resulting watersheds are shown here:

![Experiment 4 watersheds](expt4_watersheds.jpg)

## Re-run with the shared harness (November 2026)

The timer scripts above are superseded by the harness in `..\harness\` (see
`..\README.md` and the pilot's README for the method). Files for the re-run:

- `expt4_outlets_prepared.csv`: the 46 outlets, each moved to the centre of
  the cell it falls in, without snapping, because the points came from the
  accumulation raster and are already on the cell wanted. Every cell drains at
  least 10 million cells (outlet 885: 13.9 million)
  (`..\harness\prepare_outlets.py expt4_outlets.csv expt4_outlets_prepared.csv --config bench_config.json --snap none`).
- `bench_config.json`: data paths, and repetitions per tool: delineator 10
  warm rounds and 6 cold runs, pysheds 5 and 3, TauDEM 3 and 3.

```powershell
..\..\.venv\Scripts\python.exe ..\harness\run_bench.py --config bench_config.json --outlets expt4_outlets_prepared.csv
```

The summary's tables include each megabasin's raster size (`raster_gcells`),
the x-axis of this experiment. pysheds holds the whole flow-direction raster
in memory, about 14.5 bytes per cell. In megabasins 77, 56, 15, 28, 29, 35, 11,
81 and 25 that is more than the 23–26 GB this laptop has free. The runner
warns about them before it starts, and the summary's Memory table marks the
runs that paged or ran out of memory. A rough estimate is 10–13 hours.


