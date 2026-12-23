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
We ended up finding outlets in 46 of the 60 basins: those whose flow
accumulation raster has a cell with more than 10 million upstream cells.

The outlets' median number of upstream cells was 10,010,214, 0.10% above the
target. Half the outlets are within 0.1% of the target, and 40 of 46 are within
1%. The largest was in megabasin 85, on Baffin Island in the Canadian Arctic
(outlet 885, 13.9 million cells). This basin has no cell with between 10
million and 13.9 million upstream cells: the accumulation skips past the
target in one step, where a large tributary joins.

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
in memory, about 14.5 bytes per cell. In the largest megabasins that is more
than this laptop has free (about 28 GB with other programs closed). The runner
warns about them before it starts, and the summary's Memory table marks the
runs that paged or ran out of memory. It takes about 11 hours. Then, from this
folder:

```powershell
..\..\.venv\Scripts\python.exe ..\harness\summarize.py results\<timestamp>
..\..\.venv\Scripts\python.exe make_figures.py results\<timestamp>
```

## Results of the re-run (December 2026)

Run on 15 December 2026, right after Experiment 3, with the same software:
delineator 3.0.0, pysheds 0.5 and TauDEM 5.5.0. It took 645 minutes. Results
are in `results/2026-12-15_0920/`, and `figures/expt4_raster_size` (PDF and
PNG) is drawn from this run. As in Experiment 3, all three tools read the
masked v4 rasters; TauDEM reads `fdir_taudem_v4`, made by
`..\data preparation for Taudem\make_taudem_fdir.py`. Every run succeeded, and
the file-cache purge was verified for all 552 cold runs.

How many times slower than delineator, as the median over the 46 outlets
(interquartile range in brackets):

| Scenario | pysheds | TauDEM |
|---|---|---|
| Warm, per outlet | 14.5 (10.2–18.1) | 78.2 (53–95) |
| Cold, from launch | 2.48 (2.00–2.81) | 6.60 (4.69–7.90) |
| Cold, excluding imports | 5.71 (4.25–6.65) | 19.8 (14.1–22.9) |

- **delineator:** its time doesn't depend on the raster's size. Warm, it took
  0.40 to 1.32 s per outlet; cold, from launch, 7.4 to 9.1 s.
- **pysheds and TauDEM:** both slow down as the raster grows. Warm, pysheds
  took 2.5 to 32 s per outlet, and TauDEM 8.5 to 101 s.
- **Memory:** pysheds peaked at about 14.5 bytes per raster cell. That is more
  than the 28 GB free in megabasins 15, 56 and 77 (31.7, 34.5 and 38.3 GB).
  Windows paged out up to 944 MB there, but every run finished. TauDEM peaked
  at 24.6 GB, in megabasin 77. delineator stayed under 1 GB.

### Compared with the November run

The November run (`results/2026-11-28_0711/`, 658 minutes) used delineator
2.3.0, the v3 rasters for delineator and pysheds, and unmasked mosaics for
TauDEM. Ratio of each outlet's median, December over November, as the median
over the 46 outlets:

| Tool | Warm, per outlet | Cold, from launch | Cold, excluding imports |
|---|---|---|---|
| delineator | 0.90 | 1.03 | 0.97 |
| pysheds | 0.99 | 0.92 | 0.88 |
| TauDEM | 0.98 | 0.99 | 0.99 |

The changes have the same causes as in Experiment 3 (see its README).
delineator splits the home catchment faster on the tiled v4 rasters. Every
tool's imports were about 0.2 s slower. pysheds reads the masked rasters
faster at setup. TauDEM's time didn't change. Peak memory didn't change either,
because the masked rasters have the same extent. Because delineator got faster,
warm pysheds and TauDEM are now 14.5 and 78.2 times slower than delineator
(November: 13.2 and 66.9).

### Check with delineator 3.1.0 (December 2026)

On 23 December 2026, the 46 outlets were delineated again with delineator 3.1.0
and the v5 data, with the harness's settings. All 46 watershed areas were the
same as in `results/2026-12-15_0920/areas.csv`. The benchmark itself was not
repeated; see Experiment 3's README for a rough check of the speed.

The raster sizes above are those of the v4 data. In v5, megabasin 35's rasters
continue past the 180° meridian, and have 3.53 billion cells instead of 1.98
billion. The other 45 rasters have the same size as before. Version 3.1.0 also
added five megabasins of ocean islands, three of them with larger rasters still
(19, 59 and 69: 7.0 to 10.1 billion cells, nearly all blank). They aren't in
this experiment, since no river there drains 10 million cells.
