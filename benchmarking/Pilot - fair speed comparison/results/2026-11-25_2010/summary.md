# Benchmark summary: 2026-11-25_2010

- Machine: Intel(R) Core(TM) i7-10610U CPU @ 1.80GHz, 4 cores, 32 GB RAM; C:: Micron 2300 NVMe 1024GB (NVMe SSD)
- Power: AC=True, {'plan': 'Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced)', 'ActiveOverlayAcPowerScheme': 'Best performance', 'ActiveOverlayDcPowerScheme': 'Balanced'}
- Antivirus: Windows Defender; real-time protection on; exclusions unknown (not run as administrator)
- Packages: {'delineator': '2.2.7', 'pysheds': '0.5', 'numpy': '2.5.5', 'numba': '0.68.1', 'shapely': '2.2.0', 'geopandas': '1.2.0', 'pyogrio': '0.13.0', 'rasterio': '1.5.2', 'pyproj': '3.8.0', 'pandas': '3.1.1', 'scipy': '1.18.1', 'pyshp': '3.1.9', 'GDAL': '3.12.2'}
- TauDEM: 5.5.0
- delineator repo: v2.2.6-25-gf0648ca-dirty
- Elapsed: 136 min

## Warm batch: seconds per outlet, setup excluded

| tool | id | megabasin | area_km2 | n | median | q25 | q75 | cv |
|---|---|---|---|---|---|---|---|---|
| delineator | 6401310 | 27 | 99.2 | 5 | 0.199 | 0.19 | 0.203 | 0.121 |
| delineator | 6604635 | 23 | 101 | 5 | 0.147 | 0.144 | 0.172 | 0.116 |
| delineator | 3649511 | 62 | 229 | 5 | 1.33 | 1.28 | 1.4 | 0.0515 |
| delineator | 6118800 | 23 | 5,680 | 5 | 0.329 | 0.326 | 0.333 | 0.0119 |
| delineator | 6401120 | 27 | 7,276 | 5 | 0.525 | 0.505 | 0.541 | 0.108 |
| delineator | 3618730 | 62 | 12,459 | 5 | 1.61 | 1.6 | 1.7 | 0.0769 |
| delineator | 6335070 | 23 | 139,703 | 5 | 1.13 | 1.11 | 1.14 | 0.0272 |
| delineator | 3618052 | 62 | 193,618 | 5 | 2.39 | 2.24 | 2.43 | 0.0554 |
| delineator | 3627035 | 62 | 1,089,047 | 5 | 3.58 | 3.49 | 3.83 | 0.0612 |
| delineator | 9 | 62 | 5,904,943 | 5 | 12.1 | 11.7 | 13 | 0.0777 |
| pysheds | 6401310 | 27 | 99.2 | 5 | 2.13 | 2.12 | 2.19 | 0.0384 |
| pysheds | 6604635 | 23 | 101 | 5 | 7.65 | 7.63 | 7.79 | 0.0527 |
| pysheds | 3649511 | 62 | 229 | 5 | 9.33 | 9.09 | 9.44 | 0.0716 |
| pysheds | 6118800 | 23 | 5,680 | 5 | 7.66 | 7.53 | 8.03 | 0.0575 |
| pysheds | 6401120 | 27 | 7,276 | 5 | 2.57 | 2.45 | 2.63 | 0.126 |
| pysheds | 3618730 | 62 | 12,459 | 5 | 9.49 | 9.44 | 9.5 | 0.0239 |
| pysheds | 6335070 | 23 | 139,703 | 5 | 10.9 | 10.5 | 11.4 | 0.0502 |
| pysheds | 3618052 | 62 | 193,618 | 5 | 11.8 | 11.8 | 12 | 0.0176 |
| pysheds | 3627035 | 62 | 1,089,047 | 5 | 27.4 | 27 | 27.8 | 0.0262 |
| pysheds | 9 | 62 | 5,904,943 | 5 | 102 | 102 | 103 | 0.00917 |
| taudem | 6401310 | 27 | 99.2 | 5 | 13.4 | 13.2 | 13.4 | 0.103 |
| taudem | 6604635 | 23 | 101 | 5 | 48.7 | 48.6 | 49.6 | 0.0291 |
| taudem | 3649511 | 62 | 229 | 5 | 57.6 | 57.1 | 58.2 | 0.0327 |
| taudem | 6118800 | 23 | 5,680 | 5 | 46.7 | 46.6 | 46.8 | 0.0075 |
| taudem | 6401120 | 27 | 7,276 | 5 | 13.1 | 12.5 | 13.2 | 0.085 |
| taudem | 3618730 | 62 | 12,459 | 5 | 57.5 | 56.9 | 58 | 0.0172 |
| taudem | 6335070 | 23 | 139,703 | 5 | 50.4 | 50.3 | 50.7 | 0.0125 |
| taudem | 3618052 | 62 | 193,618 | 5 | 60.7 | 60.3 | 61 | 0.0441 |
| taudem | 3627035 | 62 | 1,089,047 | 5 | 74.9 | 74.1 | 75.2 | 0.0119 |
| taudem | 9 | 62 | 5,904,943 | 5 | 149 | 149 | 150 | 0.0157 |

## Cold one-off: seconds from process launch to polygon, data purged from cache

| tool | id | megabasin | area_km2 | n | median | q25 | q75 | cv | median_excl_imports | purge_ok |
|---|---|---|---|---|---|---|---|---|---|---|
| delineator | 6401310 | 27 | 99.2 | 3 | 6.65 | 6.65 | 6.85 | 0.0341 | 1.78 | True |
| delineator | 6604635 | 23 | 101 | 3 | 6.7 | 6.57 | 6.77 | 0.0305 | 1.71 | True |
| delineator | 3649511 | 62 | 229 | 3 | 8.08 | 8.06 | 8.78 | 0.0965 | 3.31 | True |
| delineator | 6118800 | 23 | 5,680 | 3 | 6.85 | 6.79 | 7.06 | 0.0412 | 2.12 | True |
| delineator | 6401120 | 27 | 7,276 | 3 | 6.81 | 6.72 | 6.86 | 0.0208 | 1.97 | True |
| delineator | 3618730 | 62 | 12,459 | 3 | 9.03 | 8.99 | 9.12 | 0.0146 | 4.39 | True |
| delineator | 6335070 | 23 | 139,703 | 3 | 7.89 | 7.83 | 8.04 | 0.0272 | 3.19 | True |
| delineator | 3618052 | 62 | 193,618 | 3 | 10.6 | 10.4 | 11 | 0.0556 | 5.5 | True |
| delineator | 3627035 | 62 | 1,089,047 | 3 | 13.5 | 13.4 | 13.7 | 0.0255 | 8.73 | True |
| delineator | 9 | 62 | 5,904,943 | 3 | 30.6 | 30.3 | 31.5 | 0.0391 | 26 | True |
| pysheds | 6401310 | 27 | 99.2 | 3 | 9.11 | 9.07 | 9.21 | 0.0159 | 4.72 | True |
| pysheds | 6604635 | 23 | 101 | 3 | 17.8 | 17.7 | 17.9 | 0.0135 | 13.4 | True |
| pysheds | 3649511 | 62 | 229 | 3 | 21.7 | 21.5 | 22 | 0.0229 | 17.1 | True |
| pysheds | 6118800 | 23 | 5,680 | 3 | 18.3 | 18 | 18.8 | 0.0463 | 13.5 | True |
| pysheds | 6401120 | 27 | 7,276 | 3 | 9.44 | 9.32 | 9.77 | 0.0486 | 4.93 | True |
| pysheds | 3618730 | 62 | 12,459 | 3 | 22.1 | 21.7 | 22.2 | 0.0284 | 17.7 | True |
| pysheds | 6335070 | 23 | 139,703 | 3 | 21.8 | 21.4 | 22.3 | 0.0392 | 17.2 | True |
| pysheds | 3618052 | 62 | 193,618 | 3 | 26 | 25.8 | 26.9 | 0.0437 | 21.5 | True |
| pysheds | 3627035 | 62 | 1,089,047 | 3 | 40 | 39.7 | 40.2 | 0.0137 | 35.7 | True |
| pysheds | 9 | 62 | 5,904,943 | 3 | 119 | 117 | 119 | 0.018 | 113 | True |
| taudem | 6401310 | 27 | 99.2 | 3 | 12.6 | 12.5 | 13.2 | 0.0603 | 12 | True |
| taudem | 6604635 | 23 | 101 | 3 | 46.5 | 45.7 | 47.4 | 0.0384 | 46.1 | True |
| taudem | 3649511 | 62 | 229 | 3 | 56.9 | 56.8 | 57.5 | 0.0145 | 56.4 | True |
| taudem | 6118800 | 23 | 5,680 | 3 | 49.9 | 48.9 | 50.6 | 0.0347 | 49.4 | True |
| taudem | 6401120 | 27 | 7,276 | 3 | 13.2 | 13.1 | 13.7 | 0.0517 | 12.7 | True |
| taudem | 3618730 | 62 | 12,459 | 3 | 57.3 | 56.4 | 57.3 | 0.0178 | 56.8 | True |
| taudem | 6335070 | 23 | 139,703 | 3 | 50.4 | 49.6 | 50.6 | 0.0205 | 49.9 | True |
| taudem | 3618052 | 62 | 193,618 | 3 | 60.4 | 60 | 61 | 0.0157 | 59.8 | True |
| taudem | 3627035 | 62 | 1,089,047 | 3 | 76 | 75 | 77.8 | 0.037 | 75.4 | True |
| taudem | 9 | 62 | 5,904,943 | 3 | 147 | 146 | 149 | 0.0211 | 147 | True |

## One-off costs per worker (medians)

import_s: importing the tool's Python libraries. setup_s: pysheds reading the whole flow-direction raster; nothing for the others. read_mb includes the imports.

| scenario | tool | megabasin | n | import_s | setup_s | read_mb |
|---|---|---|---|---|---|---|
| cold | delineator | 23 | 9 | 4.61 | 1.7e-06 | 39.3 |
| cold | delineator | 27 | 6 | 4.72 | 1.85e-06 | 39.3 |
| cold | delineator | 62 | 15 | 4.61 | 1.6e-06 | 39.3 |
| cold | pysheds | 23 | 9 | 4.41 | 4.66 | 169 |
| cold | pysheds | 27 | 6 | 4.35 | 1.19 | 43 |
| cold | pysheds | 62 | 15 | 4.33 | 6.78 | 433 |
| cold | taudem | 23 | 9 | 0.389 | 0.000333 | 5.29 |
| cold | taudem | 27 | 6 | 0.371 | 0.000322 | 5.29 |
| cold | taudem | 62 | 15 | 0.395 | 0.000335 | 5.29 |
| warm | delineator | 23 | 5 | 4.59 | 1.6e-06 | 39.3 |
| warm | delineator | 27 | 5 | 4.93 | 1.6e-06 | 39.3 |
| warm | delineator | 62 | 5 | 4.66 | 1.7e-06 | 39.3 |
| warm | pysheds | 23 | 5 | 4.55 | 4.86 | 169 |
| warm | pysheds | 27 | 5 | 4.72 | 1.26 | 43 |
| warm | pysheds | 62 | 5 | 4.31 | 6.75 | 433 |
| warm | taudem | 23 | 5 | 0.397 | 0.00035 | 5.29 |
| warm | taudem | 27 | 5 | 0.423 | 0.000324 | 5.29 |
| warm | taudem | 62 | 5 | 0.385 | 0.000309 | 5.29 |

## How many times slower than delineator (other tool's median / delineator's median, paired by outlet)

| scenario | metric | tool | n | median | q25 | q75 | min | max |
|---|---|---|---|---|---|---|---|---|
| cold | cold_excl_imports_s | pysheds | 10 | 4.21 | 3.94 | 5.34 | 2.5 | 7.8 |
| cold | cold_excl_imports_s | taudem | 10 | 11.9 | 7.22 | 16.7 | 5.65 | 26.9 |
| cold | wall_since_launch_s | pysheds | 10 | 2.67 | 2.45 | 2.74 | 1.37 | 3.87 |
| cold | wall_since_launch_s | taudem | 10 | 6.01 | 5.02 | 6.81 | 1.89 | 7.29 |
| warm | total_s | pysheds | 10 | 8.05 | 6.17 | 10.5 | 4.9 | 52 |
| warm | total_s | taudem | 10 | 39.5 | 25.1 | 61.6 | 12.4 | 331 |

Per outlet: speedups.csv

## Area agreement (km², ellipsoidal, same method for every tool)

| id | delineator | pysheds | taudem | max_rel_diff_vs_delineator |
|---|---|---|---|---|
| 9 | 5,904,943 | 5,904,943 | 5,904,943 | 1.57783e-10 |
| 6335070 | 139,703 | 139,703 | 139,703 | 2.08527e-10 |
| 3627035 | 1,089,047 | 1,089,047 | 1,089,047 | 1.46971e-09 |
| 3618052 | 193,618 | 193,618 | 193,618 | 4.78472e-09 |
| 6401120 | 7,276 | 7,276 | 7,276 | 1.17897e-08 |
| 3618730 | 12,459 | 12,459 | 12,459 | 1.48189e-08 |
| 6118800 | 5,680 | 5,680 | 5,680 | 3.57201e-08 |
| 6401310 | 99.216 | 99.216 | 99.216 | 5.70071e-08 |
| 3649511 | 228.539 | 228.539 | 228.539 | 2.16189e-07 |
| 6604635 | 101.023 | 101.023 | 101.023 | 5.30898e-07 |

## Phases, warm medians (s): delineator

| id | area_km2 | locate | upstream_query | upstream_area | home_geometry | raster_split | upstream_union | other |
|---|---|---|---|---|---|---|---|---|
| 6401310 | 99.2 | 0.0504 | 0.000431 | 0.00397 | 0.0152 | 0.114 |  | 0.0122 |
| 6604635 | 101 | 0.0319 | 0.000336 | 0.00213 | 0.0106 | 0.0919 |  | 0.00991 |
| 3649511 | 229 | 0.0323 | 1.13 | 0.00217 | 0.00952 | 0.0885 | 0.0265 | 0.0119 |
| 6118800 | 5,680 | 0.0298 | 0.0527 | 0.00189 | 0.00959 | 0.0589 | 0.152 | 0.0267 |
| 6401120 | 7,276 | 0.06 | 0.0323 | 0.00255 | 0.0113 | 0.1 | 0.256 | 0.0726 |
| 3618730 | 12,459 | 0.0335 | 1.18 | 0.002 | 0.00976 | 0.105 | 0.222 | 0.0554 |
| 6335070 | 139,703 | 0.0303 | 0.0865 | 0.00203 | 0.00991 | 0.0692 | 0.558 | 0.353 |
| 3618052 | 193,618 | 0.0291 | 1.24 | 0.00207 | 0.0101 | 0.0841 | 0.597 | 0.366 |
| 3627035 | 1,089,047 | 0.0308 | 1.45 | 0.00203 | 0.00988 | 0.0595 | 1.37 | 0.651 |
| 9 | 5,904,943 | 0.0278 | 2.57 | 0.00209 | 0.00978 | 0.0982 | 7.15 | 2.23 |

## Phases, warm medians (s): pysheds

| id | area_km2 | catchment | clip_view | polygonize |
|---|---|---|---|---|
| 6401310 | 99.2 | 1.11 | 0.973 | 0.00753 |
| 6604635 | 101 | 3.98 | 3.65 | 0.00612 |
| 3649511 | 229 | 4.88 | 4.24 | 0.00648 |
| 6118800 | 5,680 | 4.01 | 3.46 | 0.0758 |
| 6401120 | 7,276 | 1.28 | 1.08 | 0.173 |
| 3618730 | 12,459 | 5.05 | 4.21 | 0.102 |
| 6335070 | 139,703 | 6.09 | 3.89 | 0.759 |
| 3618052 | 193,618 | 6.59 | 4.32 | 0.769 |
| 3627035 | 1,089,047 | 17.3 | 5.91 | 4.18 |
| 9 | 5,904,943 | 70.4 | 11.9 | 19.2 |

## Phases, warm medians (s): taudem

| id | area_km2 | write_outlet | gagewatershed | vectorize | taudem_read | taudem_compute | taudem_write | taudem_total |
|---|---|---|---|---|---|---|---|---|
| 6401310 | 99.2 | 0.00373 | 11.3 | 1.88 | 1.69 | 4.1 | 1.33 | 7.09 |
| 6604635 | 101 | 0.00388 | 44.5 | 4.34 | 7.69 | 17.5 | 4.3 | 30.3 |
| 3649511 | 229 | 0.00319 | 52.8 | 5.4 | 10 | 21.6 | 4.93 | 36.5 |
| 6118800 | 5,680 | 0.00371 | 42.4 | 4.28 | 6.32 | 17.8 | 4.4 | 29 |
| 6401120 | 7,276 | 0.00404 | 11.2 | 1.94 | 1.78 | 4 | 1.25 | 7.02 |
| 3618730 | 12,459 | 0.00346 | 52.3 | 5.18 | 10.1 | 20.8 | 4.91 | 36.1 |
| 6335070 | 139,703 | 0.00347 | 44.8 | 5.73 | 8.43 | 18.8 | 4.28 | 30.4 |
| 3618052 | 193,618 | 0.00355 | 54.4 | 6.47 | 10.8 | 23.1 | 5.09 | 39 |
| 3627035 | 1,089,047 | 0.00342 | 63.5 | 11.2 | 8.93 | 33.2 | 5.04 | 47 |
| 9 | 5,904,943 | 0.0034 | 123 | 27.3 | 9.74 | 89.4 | 5.37 | 105 |

## Resource use per delineation (medians)

read_mb: logical bytes read by the process tree, cache hits included. cpu_per_wall above 1 means several cores were busy (TauDEM's MPI ranks also spin while waiting). system_paged_in_mb: see Memory below.

| scenario | tool | id | area_km2 | read_mb | write_mb | cpu_per_wall |
|---|---|---|---|---|---|---|
| cold | delineator | 6401310 | 99.2 | 6.91 | 6.9e-05 | 1.5 |
| cold | delineator | 6604635 | 101 | 5.35 | 6.6e-05 | 1.48 |
| cold | delineator | 3649511 | 229 | 959 | 7e-05 | 1.19 |
| cold | delineator | 6118800 | 5,680 | 17.7 | 5.6e-05 | 1.55 |
| cold | delineator | 6401120 | 7,276 | 8.29 | 6.7e-05 | 1.7 |
| cold | delineator | 3618730 | 12,459 | 999 | 6.6e-05 | 1.05 |
| cold | delineator | 6335070 | 139,703 | 32.9 | 7.3e-05 | 1.22 |
| cold | delineator | 3618052 | 193,618 | 1,017 | 6.8e-05 | 0.977 |
| cold | delineator | 3627035 | 1,089,047 | 1,123 | 7.5e-05 | 0.773 |
| cold | delineator | 9 | 5,904,943 | 1,899 | 1.96 | 0.654 |
| cold | pysheds | 6401310 | 99.2 | 0.243 | 1e-05 | 1.35 |
| cold | pysheds | 6604635 | 101 | 0.243 | 1e-05 | 1.15 |
| cold | pysheds | 3649511 | 229 | 0.243 | 1e-05 | 1.13 |
| cold | pysheds | 6118800 | 5,680 | 0.243 | 1e-05 | 1.15 |
| cold | pysheds | 6401120 | 7,276 | 0.243 | 1e-05 | 1.39 |
| cold | pysheds | 3618730 | 12,459 | 0.243 | 1e-05 | 1.13 |
| cold | pysheds | 6335070 | 139,703 | 0.243 | 1e-05 | 1.12 |
| cold | pysheds | 3618052 | 193,618 | 0.243 | 1e-05 | 1.1 |
| cold | pysheds | 3627035 | 1,089,047 | 0.243 | 1e-05 | 1.07 |
| cold | pysheds | 9 | 5,904,943 | 0.243 | 1e-05 | 1.05 |
| cold | taudem | 6401310 | 99.2 | 32.6 | 34.6 | 2.84 |
| cold | taudem | 6604635 | 101 | 193 | 94.3 | 2.9 |
| cold | taudem | 3649511 | 229 | 466 | 110 | 2.97 |
| cold | taudem | 6118800 | 5,680 | 194 | 95.2 | 2.89 |
| cold | taudem | 6401120 | 7,276 | 33.4 | 35.3 | 2.79 |
| cold | taudem | 3618730 | 12,459 | 468 | 110 | 2.9 |
| cold | taudem | 6335070 | 139,703 | 212 | 100 | 2.84 |
| cold | taudem | 3618052 | 193,618 | 480 | 114 | 2.84 |
| cold | taudem | 3627035 | 1,089,047 | 524 | 129 | 2.58 |
| cold | taudem | 9 | 5,904,943 | 572 | 142 | 1.89 |
| warm | delineator | 6401310 | 99.2 | 5.4 | 6.9e-05 | 4.16 |
| warm | delineator | 6604635 | 101 | 3.84 | 6.6e-05 | 1.78 |
| warm | delineator | 3649511 | 229 | 957 | 7e-05 | 1.24 |
| warm | delineator | 6118800 | 5,680 | 16.2 | 5.6e-05 | 3.02 |
| warm | delineator | 6401120 | 7,276 | 6.79 | 6.7e-05 | 3.25 |
| warm | delineator | 3618730 | 12,459 | 997 | 6.6e-05 | 1.49 |
| warm | delineator | 6335070 | 139,703 | 31.3 | 7.3e-05 | 1.7 |
| warm | delineator | 3618052 | 193,618 | 1,015 | 6.8e-05 | 1.27 |
| warm | delineator | 3627035 | 1,089,047 | 1,121 | 7.5e-05 | 1.19 |
| warm | delineator | 9 | 5,904,943 | 1,898 | 1.96 | 1.05 |
| warm | pysheds | 6401310 | 99.2 | 0 | 1e-05 | 1.26 |
| warm | pysheds | 6604635 | 101 | 0 | 1e-05 | 1.08 |
| warm | pysheds | 3649511 | 229 | 0 | 1e-05 | 1.07 |
| warm | pysheds | 6118800 | 5,680 | 0 | 1e-05 | 1.09 |
| warm | pysheds | 6401120 | 7,276 | 0 | 1e-05 | 1.29 |
| warm | pysheds | 3618730 | 12,459 | 0 | 1e-05 | 1.06 |
| warm | pysheds | 6335070 | 139,703 | 0 | 1e-05 | 1.07 |
| warm | pysheds | 3618052 | 193,618 | 0 | 1e-05 | 1.07 |
| warm | pysheds | 3627035 | 1,089,047 | 0 | 1e-05 | 1.05 |
| warm | pysheds | 9 | 5,904,943 | 0 | 1e-05 | 1.04 |
| warm | taudem | 6401310 | 99.2 | 32.1 | 34.6 | 2.84 |
| warm | taudem | 6604635 | 101 | 192 | 94.3 | 2.89 |
| warm | taudem | 3649511 | 229 | 465 | 110 | 2.91 |
| warm | taudem | 6118800 | 5,680 | 194 | 95.2 | 2.88 |
| warm | taudem | 6401120 | 7,276 | 32.8 | 35.3 | 2.82 |
| warm | taudem | 3618730 | 12,459 | 467 | 110 | 2.98 |
| warm | taudem | 6335070 | 139,703 | 211 | 100 | 2.86 |
| warm | taudem | 3618052 | 193,618 | 480 | 114 | 2.88 |
| warm | taudem | 3627035 | 1,089,047 | 523 | 129 | 2.56 |
| warm | taudem | 9 | 5,904,943 | 571 | 142 | 1.91 |

## Memory

peak_gb: peak committed memory of a worker's whole process tree (warm workers include setup). estimate_gb: what the runner expected from the raster size. max_paged_out_mb: the most the system wrote out to make room in memory during one setup or delineation. paged_runs: setups and delineations that wrote out more than 500 MB (or, warm, read in more). All rows: memory.csv.

No run paged, ran out of memory, failed or timed out.

| tool | megabasin | raster_gcells | estimate_gb | peak_gb | free_gb_at_start | max_paged_out_mb | paged_runs | failures_or_timeouts | out_of_memory |
|---|---|---|---|---|---|---|---|---|---|
| delineator | 23 |  |  | 0.737 | 25.3 |  | 0 | 0 | False |
| delineator | 27 |  |  | 0.727 | 25.3 |  | 0 | 0 | False |
| delineator | 62 |  |  | 0.927 | 25.3 |  | 0 | 0 | False |
| pysheds | 23 |  |  | 20.4 | 22.4 |  | 0 | 0 | False |
| pysheds | 27 |  |  | 6.29 | 24.4 |  | 0 | 0 | False |
| pysheds | 62 |  |  | 23.7 | 22 |  | 0 | 0 | False |
| taudem | 23 |  |  | 13 | 25.5 |  | 0 | 0 | False |
| taudem | 27 |  |  | 3.95 | 25.5 |  | 0 | 0 | False |
| taudem | 62 |  |  | 15.2 | 25.5 |  | 0 | 0 | False |

## Repetitions

N so that the standard error of each outlet's median is within 5% of it, set by the noisiest outlet: n_needed_sd from the standard deviation (one outlier inflates it), n_needed_iqr from the interquartile range.

| scenario | tool | n_used | median_cv | max_cv | worst_outlet | n_needed_sd | n_needed_iqr |
|---|---|---|---|---|---|---|---|
| cold | delineator | 3 | 0.0323 | 0.0965 | 3649511 | 6 | 3 |
| cold | pysheds | 3 | 0.0257 | 0.0486 | 6401120 | 2 | 1 |
| cold | taudem | 3 | 0.0279 | 0.0603 | 6401310 | 3 | 2 |
| warm | delineator | 5 | 0.0691 | 0.121 | 6401310 | 10 | 13 |
| warm | pysheds | 5 | 0.0443 | 0.126 | 6401120 | 10 | 3 |
| warm | taudem | 5 | 0.0231 | 0.103 | 6401310 | 7 | 1 |

Cache purge verified for 90 of 90 cold runs.
