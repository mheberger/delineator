# Validating and Benchmarking the `delineator` Python package

Matthew Heberger, matt@mghydro.com

July 2026

These scripts and files are for testing the speed and accuracy 
of the Python package `delineator` and comparison to other
watershed delineation methods. This is described in my 2026 manuscript
submitted to the Journal *Computers & Geosciences*. This document describes
the files in the `delineator` GitHub repository: https://github.com/mheberger/delineator.

My goal is to provide all the information here to repeat these experiments and to
verify the results of my validation and benchmarking.

These files are organized into four main experiments. Each folder contains
a README with more information, and the scripts and data needed to repeat the 
experiments. The folder structure is as follows:

```
📁 delineator\
└─ 📁 benchmarking\
	├─📁 data preparation for Taudem\
	├─📁 Experiment 1 - validate watershed boundaries\
	├─📁 Experiment 2 - check accuracy\
	├─📁 Experiment 3 - benchmark speed, vary basin area\
	├─📁 Experiment 4 - benchmark speed, vary input size\
	├─📁 harness\
	├─📁 Pilot - fair speed comparison\
	├─Benchmarking Results.xlsx
	└─README.md
```

The purpose of **Experiment 1** was to validate the correctness of the watershed
boundaries output by `delineator`. Watershed delineation with a flow-direction
raster is deterministic, so any software package should give the same result when 
it is using the same input data or flow-direction raster. Experiment 1 tests whether the watersheds created by `delineator` are the 
same as those created with two industry-standard software packages, `TauDEM` and `pysheds`. 
The MERIT-Hydro raster data required some processing before it could be used with TauDEM. 
Data processing scripts are in folder `data preparation for Taudem`.


In **Experiment 2**, the purpose was to determine whether the watersheds created with 
`delineator` are reasonable and accurate, i.e., whether the boundaries are true, 
by comparing them to US Geological Survey watershed boundaries for river gaging
stations in the continental United States. 
In one sense, this experiment is a test of the MERIT-Hydro dataset, which has a
relatively coarse resolution (~90 m) compared to publicly available US datasets
like the 10 m resolution National Elevation Dataset.


**Experiment 3** tests the claim that `delineator` is faster than other software 
packages. Here, I used Python scripts to benchmark delineation time for
three software packages. The original run used:

 - TauDEM v5, https://hydrology.usu.edu/taudem/taudem5/
 - pysheds v0.4, https://github.com/pysheds/pysheds 
 - delineator v2.2.0 

The results in the manuscript come from the December 2026 re-run, with
TauDEM 5.5.0 (run with 4 MPI processes), pysheds 0.5 and delineator 3.0.0;
see below.


We saw in Experiment 3 that the delineation time for `pysheds` and `TauDEM` 
varies depending on the size of the flow direction raster. In **Experiment 4**,
 I tested the effect of input file size more methodically. 

The results of the original runs of experiments 3 and 4 are summarized in the
Excel workbook `Benchmarking Results.xlsx`. The manuscript's results and
figures come from the re-runs described below.

Note: For the benchmarking experiments, I had to decide what to wrap in the timer. 
I am only including the "marginal" processing time for delineating a watershed, 
after the preliminaries are taken care of. For example, with TauDEM, the first step
of snapping pour points is done in batch mode for many outlets at once and outputs
a shapefile which is the input for the next step. I have not included this in the 
benchmarking. 

## Re-running Experiments 3 and 4 (November and December 2026)

Experiments 3 and 4 were re-run with a shared harness in `harness\`, after
a pilot in `Pilot - fair speed comparison\`. The November 2026 runs used
delineator 2.3.0 and the v3 data. The December 2026 runs used delineator 3.0.0
and the v4 rasters, which are masked to their megabasin and tiled, for all
three tools. TauDEM read copies made by
`data preparation for Taudem\make_taudem_fdir.py`. Each experiment's README
gives the results and compares the two runs; both runs' results folders are
kept. The pilot's README explains the
method: every tool starts from the same pre-snapped cell centre and stops at
a polygon in memory; warm (batch) and cold (one-off, file cache purged)
scenarios are timed separately; each tool is repeated, in shuffled order, and
reported as a median with its spread. CPU time, bytes read, peak memory and
paging are recorded for every run.

| Script in `harness\` | Purpose |
|---|---|
| `prepare_outlets.py` | Moves each requested outlet to the centre of its grid cell, snapping first if asked |
| `run_bench.py` | Runs the warm and cold scenarios; writes `results\<timestamp>\` next to the config |
| `summarize.py` | Tables from a results folder: `summary.md` plus CSVs |
| `tools.py`, `worker.py` | The three tools behind one interface, and the per-block worker process |
| `winperf.py`, `machine_info.py` | Windows accounting, cache purge and paging counter; machine and software metadata |

Each experiment folder holds its `bench_config.json` (data paths and
repetitions per tool) and its prepared outlets. From that folder:

```powershell
..\..\.venv\Scripts\python.exe ..\harness\run_bench.py --config bench_config.json --outlets expt3_outlets_prepared.csv --quick
..\..\.venv\Scripts\python.exe ..\harness\run_bench.py --config bench_config.json --outlets expt3_outlets_prepared.csv
..\..\.venv\Scripts\python.exe ..\harness\summarize.py "results\<timestamp>"
```

Use `expt4_outlets_prepared.csv` in Experiment 4. Run from a plain PowerShell
window, on mains power, with other programs closed: pysheds needs up to
about 24 GB in Experiment 3. In Experiment 4 it needs more than the free memory
(about 28 GB) in megabasins 15, 56 and 77, which the summary then marks as
paged. Experiment 3 takes about 14 hours, and Experiment 4 about 11.

## Computer specs

I ran all the benchmarking experiments on my circa 2020 laptop:

```
Dell Latitude 5510 laptop
Intel(R) Core(TM) i7-10610U CPU @ 1.80GHz
4 Core(s), 8 Logical Processor(s)
32 GB RAM
NVMe solid-state drive
Windows 11, 64-bit operating system, x64-based processor
```

All the scripts ran in the same Python virtual environment, with Python 3.14.
All three tools read the same flow-direction rasters, which are set to no-data
outside their megabasin. For TauDEM, the flow directions were converted to its
own codes (see `data preparation for Taudem`).
