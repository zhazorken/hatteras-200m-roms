# Tool reference

Paths below are relative to `tools/`. For the order of work use RUNBOOK.md; the scripts wrap these tools.

2 km East Coast run -> 600 m Hatteras -> 200 m NC shelf and Gulf Stream.
One command builds a case with any mix of features. Everything is off unless you name it.

## Setup
1. Get UCLA-ROMS (tested with commit 0535130) and set `ROMS_ROOT`, `MPIHOME`, `NETCDFHOME`, `COMPILER` as its readme says.
2. Build `partit` and `ncjoin` in `$ROMS_ROOT/Tools-Roms` and put them on your PATH.
3. Python: numpy, scipy, netCDF4. For `make_forcing.py` also `pip install roms-tools` (tested with 5.6.0).

## Vertical levels
ROMS saves edge data for a nest on the **parent's** levels. `prep/edge_levels.py` moves them to the nest's levels by depth.
Skipping it gave edge temperatures up to 2.4 C wrong in a test with your 2 km settings (6, 6, 250) and the nest's (5, 2, 300). The checker stops if the levels disagree.

## Which winds
UCLA's high-resolution California work (Kessouri et al. 2022, Hypolite et al.) uses hourly winds from a 6 km WRF run, not a global reanalysis.
No matching UCLA run was found for the East Coast. `prep/conus404.py` uses CONUS404: 4 km, hourly, WRF, Oct 1979 to Sep 2024, driven by ERA5.
It covers all of the 600 m and 200 m grids but only about half of the 2 km grid, so keep ERA5 there (`make_forcing.py era5`).
Running the 600 m nest with each product is a cheap, useful test of how much fine-scale wind matters here.

**Air temperature and humidity height:** ROMS assumed 10 m; both products give 2 m. `--tq-height 2` is now the default. In the small test the old setting understated heat loss by about 20 W/m2. Use `--tq-height 10` only to reproduce older runs.

## Where to run
| Case | Cores | Core-hours for 10 days | Where |
|---|---|---|---|
| `mid200_grd.nc`, 512 x 512 x 60, 102 km box | 48 | about 130 | one Longleaf node (`--cluster longleaf`) |
| 600 m, 1000 x 1000 x 100 | 384 | 350 to 700 | Sycamore, or one large Longleaf node |
| 200 m, 1792 x 2304 x 100 | 1,792 | 3,200 to 6,700 | Expanse or Sycamore |

Core-hours are estimates from speed measured on a 2-core test machine. Longleaf jobs must stay on one node.

## Features (`python make_case.py --list`)
| Switch | Adds | Extra input | Checked on the toy |
|---|---|---|---|
| bulk | surface forcing from CONUS404 (4 km WRF) or ERA5 | FRC with bulk variables | fluxes sensible, day-night cycle right |
| tides | tides at open edges | TIDE | 0.510 m in model, 0.511 m in file |
| tidepot | tidal potential | TIDE | acceleration matches theory to 0.01% |
| rivers | volume, heat, salt | RIVER | 500.0 m3/s delivered for 500 asked |
| dye | Gulf Stream and shelf dyes | `prep/add_dyes.py` | two dyes sum to 1 within 1e-7 |
| floats | online particles | none | stay evenly spread in depth; hold temperature to 0.003 C over 18 h (median) |
| uvbudget | momentum budget | none | closes to 3e-6 of the tendency |
| tsbudget | heat and salt budgets | none | heat closes to 6e-5 of the tendency |
| pflux | internal-tide energy flux | none | runs; size not verified |
| zslice | hourly depth slices | none | T matches own interpolation; u and v at 0.5 m match the surface within 0.001 m/s |
| surface | hourly surface u, v, T, S | none | identical to the 3-D top level |
| fluxout | surface fluxes received | none | runs |
| avg | averages | none | equals the mean of all steps |
| extract | boundaries for a child | EDATA (`prep/make_edata.py`) | T, S within 2e-6 of the parent |
| isoneutral | tracer damping along density surfaces | none | runs; changes temperature by 0.001 C (rms) in 6 h; costs 23% more time |
| nonhydro | nonhydrostatic solver | build NHMG first | runs 10 steps; accuracy not verified |

Output-only switches leave the solution bit-for-bit unchanged.

**Tides in nests:** use `tides` only at the outermost grid. A 600 m or 200 m nest gets them through its parent's 30-minute boundaries; adding `tides` there counts them twice. `tidepot` belongs on every grid.

**Restarts:** set `--ini` to the restart file with `--ini-rec 2`. Record 1 gives an approximate restart with only a warning in the log. Restarts are bit-for-bit exact, except with rivers: up to 0.001 m/s, within a few cells of the mouth.

## The 2 km parent run, as recorded in its output
Started 22 April 2018 from `eastcoast_ini20180422`, 28,800 steps of 180 s (60 days), 80 fast steps, 512 processors (32 x 16).
Levels theta_s 6, theta_b 6, hc 250. Edges open on the east, north and south, with SPONGE_TUNE, v_sponge 200 and ubind 0.2. Bottom roughness 2 cm. ADV_ISONEUTRAL on.
Rerunning it with boundary output for 22 April to 11 May would take roughly 200 core-hours. ROMS git version 7b470a48.

## Experiments from the proposal
| Experiment | How |
|---|---|
| No Gulf Stream variability | `prep/variants.py lowpass bry.nc out.nc --days 30` |
| No synoptic wind | `prep/variants.py lowpass bulk.nc out.nc --days 30 --only uwnd,vwnd` (also lowers mean stress: report it) |
| No tides | leave out `tides` and `tidepot`, and drive the nest from a parent run without tides |
| Smooth bottom | `prep/variants.py smoothgrid grd.nc out.nc --km 20`, then remake ini and bry on that grid |
| Resolution | same `--on` list on the 2 km, 600 m and 200 m grids |

A 30-day low-pass needs boundary and wind files much longer than 30 days.

## How this follows UCLA-ROMS practice
Compared with the published UCLA Gulf Stream nests (Gula et al. 2015, J. Phys. Oceanogr. 45, 690-715), the nesting paper (Mason et al. 2010, Ocean Modelling 35, 1-15), the UCLA-ROMS examples, and your 2 km setup.

| Choice | Practice | Here |
|---|---|---|
| Open edges | Flather (depth-mean), Orlanski (3-D and T, S) | same |
| Nest depths near the edge | matched to the parent | blended over 30 cells |
| Net flow through the edges | removed | `prep/conserve_volume.py`; use a 25 h window with tides (my addition: the paper's case had none) |
| Vertical mixing | KPP, surface and bottom | same |
| Bottom drag | log law, roughness 1 cm | same |
| Slope number | at most 0.2 | same limit |
| hc | 300 m | same for the nests |
| Stretching | theta_s 7, theta_b 2, 50 levels (Gula) | 5, 2, 100 levels for the nests. The 2 km run used 6, 6 with hc 250; its files record that and the converter reads it |
| Grid ratio between nests | about 2.5 to 3.3 | 3.4 and 2.9 |
| Wind stress and currents | current feedback included | always on with `bulk` |
| Edge damping | 1 m2/s in the examples | 20 at 200 m, chosen by test |
| Boundary updates | as often as practical | every 30 min |
| Spin-up | de Marez et al. (2020): 4 days before using a nest at 150-300 m | 25 days at 600 m, then drop 4 days at 200 m (RUNBOOK) |

Leave the outer 10 to 15 cells out of any analysis.

## Comparing with observations
`validate/compare_obs.py points` handles gliders, moorings, CTDs and current meters (a CSV of time, lon, lat, depth, value).
`validate/compare_obs.py map` handles gridded satellite temperature or sea level. Both report bias, error and correlation.
On fake observations made from the model with a known offset, both recovered the offset (0.500 C for points, 0.300 C for the map).

## Trial of the process experiments (400 m toy, 3 days)
Always run a twin with tiny random changes to the start. In the trial its surface temperature differed by 0.034 C (rms), and tides alone (0.023 C) fell below that. Scripts and numbers are in `trial_experiments/`.

## Changes to ROMS (`patches/`, copied into every case; differences in `gnu_patches/`)
1. Floats: ROMS rounded the number per column down, so sparse seeding on small cells gave no floats and no error.
2. Floats: one sitting exactly at the surface was never checked for leaving, and stopped the whole run.
3. Floats: the lines that set vertical velocity were commented out, so floats moved up and down on uninitialized memory.
4. Floats: refilling at open edges now follows the actual inflow at each depth. The array can no longer overfill.
5. Child boundaries can carry the dyes.
6. Air temperature and humidity heights are set in `tq_height.opt` (2 m by default; was 10 m).
7. Floats: a processor that holds none no longer sorts an empty list, which could overwrite memory. Float tags stay unique above 215 processors.
8. Depth slices: `u` was never written. All runs before December 22, 2026 have it empty.
9. Edge data for a child: T, S, u and v were one step older than their time stamp.
10. Compiler fixes for gfortran, and a tile-size fix for one-tile-wide layouts.

## Not tested yet
- The 600 m and 200 m production cases compile (200 m also with 13 features on) but have not been run at full size.
- `run.sl` has not been submitted on a real cluster. The whole chain ran with stand-in Slurm commands.
- `make_grids.py` with the real SRTM15 file (it ran on a made-up one). Without it, depths are interpolated from the 2 km grid and hold no detail below about 4 km.
- `conus404.py` ran on a made-up file on the real CONUS404 projection, not on the online store.
- `make_forcing.py`: tides and rivers ran on made-up raw files, and era5 with a local file; streaming ERA5 has not been run; ini and bry (GLORYS) have not been run.

## Tests
`../tests/run_test.sh NAME FEATURES STEPS` builds and runs a small coastal case; `check.py`, `test_checker.py`, `restart_test.sh` hold the checks above. Edit the paths at the top of the shell scripts.
