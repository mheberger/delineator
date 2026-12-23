# Benchmarking Experiment 3: Comparing delineation time to other software packages

For this experiment, I delineated a set of watersheds of varying sizes. For the
locations, I used the catalog of the GRDC, the Global Runoff Data Center. 

## Sampling

In working with various watershed delineation software, I noticed that it 
generally takes longer when you are dealing with large files. I wanted to 
control for this somewhat, so I decided to draw samples from 3 of the major
basins, which I call megabasins. I set out to draw 30 samples from each, but
the Iceland basin (#27), does not have that many gages, so I ended up with 22 
for that basin and a total sample size of 82 watershed outlets.

I also wished to create watersheds of various sizes. So, within each megabasin, 
I stratified the gages into 10 groups by area (deciles computed from that 
megabasin's gages), with the script `sampler.py`. The GRDC catalog contained
10,360 stations in 2023. Before stratifying, I eliminated gages with small
watersheds (under 100 km², by the area GRDC reports) or no reported area.
Iceland has no large rivers, so its outlets drain at most 7,300 km².

I also wished to test the performance on very large watersheds. Based on my
experience running the Global Watersheds web app, these are very popular, 
with many requests for the Amazon, Nile, and Mississippi every day. So I 
manually selected the 3 gages with the largest drainage areas in the Amazon 
basin (megabasin 62) for inclusion (areas as reported by GRDC):

| GRDC id | Station | Area (km²) |
|---|---|---|
| 3629001 | Amazon River at Óbidos | 4,680,000 |
| 3618001 | Careiro, Paraná do Careiro | 2,583,079 |
| 3621000 | Amazon River at Manacapuru | 2,147,736 |

I also added one ungaged point, the Amazon River at its mouth, to include the
world's largest watershed (5.9 million km² as delineated from MERIT-Hydro).

By GRDC's areas, the watersheds range from 100 km² to 4.7 million km²; as
delineated from MERIT-Hydro, two are slightly smaller than 100 km².


## Watershed Delineation Scripts

The delineation process is controlled with these scripts:

- `delineator_timer.py`
- `pysheds_timer.py`
- `taudem_timer.py`


TauDEM is a Windows executable. The script `taudem_timer.py` is a test harness
that invokes TauDEM using the `subprocess` module. The delineation time that
I recorded and report here does not include the time to read input geodata, 
snap pour points, or to write output data. 

One of the features of TauDEM is the ability to run it in parallel. To make 
the benchmarking comparison fair, I tried to run TauDEM as fast as possible
on my laptop. My understanding is that, when running TauDEM with `mpiexec`, 
you should set `-n` to the number of physical CPU cores on your machine 
(not logical/hyperthreaded cores). My mid-range Dell laptop shows (from running `msinfo32`):

Processor: Intel(R) Core(TM) i7-1061OU CPU @ 1.80 GHz, 2304 Mhz, 4 Core(s), 8 Logical Processor(s)

Similarly, the script `pysheds_timer.py` benchmarks the time required
to delineate individual watersheds using `pysheds`. Here, the timer
does not include the time to read the flow direction and flow 
accumulation raster data files, and reports the time required to
create the watershed polygon, but not saving it to disk. 

## Results

I compiled the results of this experiment and made plots for the manuscript
in `Benchmarking Results.xlsx`.

## Re-run with the shared harness (November 2026)

The timer scripts above are superseded by the harness in `..\harness\` (see
`..\README.md` and the pilot's README for the method). Files for the re-run:

- `expt3_outlets_prepared.csv`: the 82 outlets, snapped with delineator's
  default threshold and moved to the centre of the snapped cell
  (`..\harness\prepare_outlets.py expt3_outlets.csv expt3_outlets_prepared.csv --config bench_config.json`).
- `bench_config.json`: data paths, and repetitions per tool: delineator 20
  warm rounds and 10 cold runs, pysheds and TauDEM 5 and 3. The pilot showed
  delineator's short runs vary the most, and it costs the least to repeat.
  TauDEM reads `fdir_taudem_v4`, made by
  `..\data preparation for Taudem\make_taudem_fdir.py`.

```powershell
..\..\.venv\Scripts\python.exe ..\harness\run_bench.py --config bench_config.json --outlets expt3_outlets_prepared.csv
```

Expect about 14 hours, most of it TauDEM: about 65 minutes per pass over the
82 outlets, whatever their size. Then, from this folder:

```powershell
..\..\.venv\Scripts\python.exe ..\harness\summarize.py results\<timestamp>
..\..\.venv\Scripts\python.exe make_figures.py results\<timestamp>
```

## Results of the re-run (December 2026)

Run on 14–15 December 2026 with delineator 3.0.0, pysheds 0.5 and TauDEM 5.5.0.
It took 855 minutes. Results are in `results/2026-12-14_1905/`: `summary.md`
and the CSVs that `summarize.py` writes. The figures in `figures/`
(`expt3_times` and `expt3_speedups`, PDF and PNG) are drawn from this run.

All three tools read the v4 rasters, which are blank outside their megabasin.
delineator and pysheds read delineator's own files. TauDEM reads copies recoded
to its flow-direction codes. Every run succeeded, and the file-cache purge was
verified for all 1,312 cold runs. The three tools' watershed areas agree to
within 5.3e-7 (relative).

How many times slower than delineator, as the median over the 82 outlets
(interquartile range in brackets):

| Scenario | pysheds | TauDEM |
|---|---|---|
| Warm, per outlet | 17.1 (11.6–37.2) | 104 (63–238) |
| Cold, from launch | 2.39 (1.42–2.52) | 6.74 (2.10–7.21) |
| Cold, excluding imports | 5.53 (2.74–6.26) | 20.2 (7.9–23.5) |

- **Warm:** delineator took 0.09 to 10.2 s per outlet (median 0.24 s),
  pysheds 2.1 to 102 s, and TauDEM 13 to 151 s. pysheds' and TauDEM's times
  are set mostly by the megabasin's raster. They rise with the watershed's
  size only above about 100,000 km².
- **Cold:** from launch, delineator took 6.8 to 17.8 s. About 4.8 s of that was
  importing its libraries.
- **Largest watershed:** for the Amazon at its mouth (id 9), warm, delineator
  took 10.2 s, pysheds 102 s, and TauDEM 151 s.

### Compared with the November run

The November run (`results/2026-11-27_0905/`, 871 minutes) used delineator
2.3.0 and the v3 rasters for delineator and pysheds. It used unmasked
flow-direction mosaics for TauDEM, converted in QGIS in 2023. The repetitions
and outlets were the same in both runs. Ratio of each outlet's median, December
over November, as the median over the 82 outlets:

| Tool | Warm, per outlet | Cold, from launch | Cold, excluding imports |
|---|---|---|---|
| delineator | 0.81 | 1.02 | 0.97 |
| pysheds | 0.97 | 0.91 | 0.87 |
| TauDEM | 0.99 | 0.99 | 0.99 |

- **delineator, warm:** 19% faster per outlet at the median, and 10% faster
  summed over all 82 outlets (72.0 s, now 64.9 s). Almost all of the gain is
  in splitting the home catchment on the raster, where the v4 rasters' tiles
  make the windowed reads faster. That phase's median fell from 0.081 s to
  0.026 s for the 49 outlets under 10,000 km². The other phases took the same
  time.
- **delineator, cold:** 2% slower from launch, but 3% faster excluding imports.
  Every tool's imports took about 0.2 s longer than in November: delineator's
  4.6 s became 4.8 s, pysheds' 4.3 s became 4.5 s, and the TauDEM worker's
  0.32 s became 0.58 s. Apart from delineator, the package versions were the
  same.
- **pysheds:** reading the whole flow-direction raster at setup was about 40%
  faster with the masked v4 files (megabasin 23: 4.8 s, now 2.9 s; 62: 7.0 s,
  now 4.1 s). That made its cold runs 9% faster; its warm runs were 3% faster.
- **TauDEM:** within 1% of November. Its new rasters have 37% (megabasin 23)
  and 32% (62) fewer cells with a flow direction. TauDEM's time follows the
  raster's extent rather than that count (see
  `..\data preparation for Taudem\README.md`).
- **Ratios:** because delineator got faster, warm pysheds and TauDEM are now
  17.1 and 104 times slower than delineator (November: 14.2 and 84.8). Cold,
  from launch, they're 2.39 and 6.74 times slower (November: 2.75 and 6.93).

### Check with delineator 3.1.0 (December 2026)

On 23 December 2026, the 82 outlets were delineated again with delineator 3.1.0
and the v5 data, with the harness's settings. All 82 watershed areas were the
same as in `results/2026-12-14_1905/areas.csv`.

The benchmark itself was not repeated, so the times and memory above are for
3.0.0. In a rough check, 12 outlets from Experiments 3 and 4 were timed warm,
in two runs with each version, both on the v5 data. The sum of the outlets'
median times was 9.9 and 7.3 s with 3.0.0, and 10.9 and 7.0 s with 3.1.0. The
two versions differed by less than two runs of the same version did.

## Aggregation ablation (December 2026)

`aggregation_ablation.py` isolates the hierarchical aggregation. For each of
the 82 outlets in `expt3_outlets_prepared.csv`, it times `delineate()` warm,
with the harness's settings, in two modes:

- `hier`: the package as shipped (levels L1-L4 plus unit catchments).
- `l0`: the hierarchy switched off. `get_hierarchical_basins` is patched to
  return every upstream unit catchment as level L0, so the union is over all
  of them, as in version 1.

Everything else is the same, so the difference is what the aggregation saves.
The script also compares the two watersheds (CAC and area). Each mode is run 3
times per outlet and the median kept; `l0` runs over 500,000 km² take minutes
each, so they run once. Upstream geometries are fetched in chunks of 2,000 ids
in both modes, which keeps the L0 query for the Amazon a manageable size.

```powershell
..\..\.venv\Scripts\python.exe aggregation_ablation.py --reps 3
```

Run on 14 December 2026 with delineator 3.0.0 (commit 76bceef) and the v4
data; it took about 30 minutes. Results in
`results/ablation_2026-12-14_0042.csv`:

- The watersheds were identical in every case: CAC 1 to 12 decimal places,
  relative area difference under 2e-14.
- Time over all 82 outlets: 68.8 s with aggregation, 1,260.6 s without.
- Median speed-up by watershed area:

| Area (km²) | Outlets | Unit catchments (median) | Polygons with aggregation (median) | Speed-up (median, range) |
|---|---|---|---|---|
| < 1,000 | 26 | 8 | 7 | 0.99 (0.95-1.17) |
| 1,000-10,000 | 23 | 54 | 11 | 1.48 (0.84-2.74) |
| 10,000-100,000 | 18 | 755 | 18 | 3.79 (1.90-7.00) |
| 100,000-1,000,000 | 9 | 6,998 | 13 | 13.1 (6.6-18.1) |
| > 1,000,000 | 6 | 57,417 | 14 | 29.0 (21.3-35.1) |

- Amazon at its mouth (id 9): 14 polygons instead of 131,449 unit
  catchments; 9.7 s instead of 317.9 s (the union alone 6.8 s instead of
  315.5 s).
- Below about 2,400 km², aggregation was sometimes slightly slower, by at
  most 16% (3617800: 0.34 s vs 0.28 s).
