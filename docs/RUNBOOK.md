# Runbook

Two routes. Do the quick one first to shake out the cluster setup.

| | Quick | Proposal quality |
|---|---|---|
| 600 m edges | daily averages, 1 to 8 May 2018 | 30-minute data from a 2 km rerun |
| Tides and fast motions | missing | included |
| Settings | `EXT_2KM=` empty, `DAYS=6`, `SPINUP_DAYS=1` | `EXT_2KM` and `FILES_2KM` point to the rerun |
| Use | testing | results |

## Cost (estimates from a 2-core test machine)
| Run | Processes | Core-hours |
|---|---|---|
| 2 km rerun, 22 April to 11 May | 512 (4 Expanse nodes) | about 200 |
| 600 m, 10 days | 384 (3 nodes) | 350 to 700 |
| mid200, 10 days | 128 (1 node) | about 130 |
| nc200 (1792 x 2304 points), 10 days | 1,792 (14 nodes) | 3,200 to 6,700 |

Expanse charges whole nodes of 128 cores. Its longest job is 48 hours.

## Steps
```
git clone git@github.com:zhazorken/hatteras-200m-roms.git hatteras && cd hatteras
bash scripts/00_find_2km_files.sh
cp scripts/config.example.sh scripts/config.sh      # edit it
bash scripts/01_setup_roms.sh
bash scripts/02_make_grids.sh                       # needs numpy, scipy, netCDF4
bash scripts/03_forcing.sh
bash scripts/04_build_600m.sh                       # must end in READY
cd YOUR_WORK_FOLDER/runs/NC600 && sbatch run.sl         # the script prints this line
bash scripts/05_build_200m.sh                       # after the 600 m run finishes
cd YOUR_WORK_FOLDER/runs/MID200 && sbatch run.sl
```
Script 04 saves edge data for both 200 m grids, so one 600 m run serves `mid200` and `nc200`.

**Python packages.** `module purge` in `env.sh` removes any Python module, so give the packages their own environment, once, after filling in `config.sh`:
```
python3 -m venv $WORK/pyenv        # type the real folder: WORK is only set inside the scripts
$WORK/pyenv/bin/pip install numpy scipy netCDF4 xarray "zarr" fsspec aiohttp
```
**Interactive job for steps 02 to 05.** They need memory: up to about 40 GB for 600 m and 60 to 100 GB for nc200.
```
srun -p compute -N 1 -n 1 --mem=0 -t 08:00:00 -A YOUR_ACCOUNT --pty bash
```
If compute nodes cannot reach the internet, run 01 and 03 on a login node. This has not been checked.

For the proposal-quality route, run `02b_parent_2km_rerun.sh` after step 2. Read the comments at its top first: rerunning in the original case folder is best.

## Test first, then results
| Setting | Test | Results |
|---|---|---|
| `DAYS` | 6 | 43 (600 m: 1 May to 13 June 2018) |
| `SPINUP_DAYS` | 1 | 25 (200 m: 26 May to 13 June) |
| `CASE200`, `TILES_200` | mid200, 16x8 | nc200, 56x32 |
| `EXTRA_CASE` | empty | `"--his 86400"` (daily snapshots, to save disk) |
| Days dropped at the start of the 200 m run | none | 4 |
| Edges | daily fields | 30-minute data |

The window is late May to mid June 2018, when large Gulf Stream meanders and a strong shelf export event were reported. The 2 km run ends on 21 June.
Cost of the results set: about 10,000 core-hours at the measured speed (2 km rerun 900, 600 m with one twin 2,900, nc200 6,100). Allow 20,000.

Why a long spin-up: one day after its start the 600 m run still looks like interpolated 2 km fields. de Marez et al. (2020) spun up a 150 to 300 m Gulf Stream nest for 4 days.

## First job
In `config.sh` set `DAYS=0.5`, `SPINUP_DAYS=0.25` and `TILES_600=16x16` (2 nodes, the debug limit). Run steps 03 and 04, then in the case folder `sbatch -p debug -t 00:30:00 run.sl`.
Look for `MAIN: DONE` in the log. Then run 05 and submit `mid200` the same way. Delete the case folders and restore the settings afterwards.
Note the time per step in this log: it is the first real measurement of speed on Expanse, and all core-hours here scale with it.

## Disk space (estimates, uncompressed)
| Run, 9 to 10 days | Model output | Files |
|---|---|---|
| mid200 | about 35 GB | 5,000 |
| 600 m | 125 to 140 GB plus edge data | 13,000 |
| nc200 | 600 to 800 GB plus about 95 GB of wind files | 73,000 |

Joining the pieces doubles this unless you use `ncjoin -d`, which deletes pieces as it goes. For long nc200 runs use daily snapshots: `EXTRA_CASE="--his 86400"`.

## Continuing a run
A restart file is written every 2 days with two records. Record 2 continues bit for bit. In the case folder, edit `case.in`:
1. Set `NRREC` to 2 and the initial file to `out/NAME_rst.DATE.nc`. Leave the pieces unjoined.
2. Set `NTIMES` to the steps that remain.
3. Give a new output name, then `sbatch run.sl`.

Floats start afresh at a restart. Run the 600 m parent in one job: a restart leaves one gap longer than 30 minutes in its edge data.

## After a run
Join the output, then check that every variable is really filled:
```
source scripts/env.sh; source scripts/lib.sh; join_out FOLDER/out '*.nc'
python tests/check_outputs.py FOLDER
```

## If something fails
| Message | Meaning |
|---|---|
| `NOT READY` | the checker lists each problem; fix those before submitting |
| `made on levels with theta_s=...` | edge data are on other vertical levels: run `tools/prep/edge_levels.py` |
| `First available forcing record is past current time` | the run starts before its edge data |
| `Ran out of time records` | the run outlasts an input file |
| Start-up reports missing `.000.nc` files | inputs not split: `python tools/check_case.py CASE --partition` |

Leave the outer 10 to 15 cells out of any analysis. Always include a twin run with a tiny change to the start.
