# Runbook

## Start here on Expanse (2 km rerun first)
Everything below runs from the repository folder. Your original 2 km folders are only read.
```
cp scripts/config.expanse.sh scripts/config.sh
bash scripts/00_python.sh                      # login node, once
bash scripts/01_setup_roms.sh                  # login node, once
sbatch -A cla342 scripts/prep_2km.sl           # grids and the 2 km case. Its log must end in PREP DONE
```
Then in `$WORK/runs/EC2K`:

| Job | Cost, core-hours | Then |
|---|---|---|
| `sbatch test.sl`: 2 model hours, 512 processes | under 100 | `bash scripts/check_2km.sh --test` must say PASS |
| `sbatch run.sl`: 22 April to 14 June 2018 | 1,735 | `bash scripts/check_2km.sh --done` must say PASS |

With `EXT_2KM=rerun`, script 04 takes its edges and start snapshot from this run. The changes against the original 2 km case are listed at the top of `02c_rerun_2km_original.sh`.
To confirm it is the same model, copy one hourly surface file of the August 2025 run to Expanse (UNC Mac: `DesktopOct/NSF25OCE/eastcoast_rnd.20180501010000.nc`) and add `--old FILE` to the last check.


Two routes. Do the quick one first to shake out the cluster setup.

| | Quick | Proposal quality |
|---|---|---|
| 600 m edges | daily averages, 1 to 8 May 2018 | 30-minute data from a 2 km rerun |
| Tides and fast motions | missing | included |
| Settings | `EXT_2KM=` empty, `DAYS=6`, `SPINUP_DAYS=1` | `EXT_2KM=rerun` |
| Use | testing | results |

## Cost (at the speed of the 2 km run on Expanse: 1,735 core-hours, 3 h 23 min on 512 processes)
| Run | Processes | Core-hours |
|---|---|---|
| 2 km rerun, 22 April to 14 June | 512 (4 Expanse nodes) | 1,735 (measured) |
| 600 m, 10 days / 43 days | 384 (3 nodes) | 720 / 3,100 (1 day took 72 on 256 processes) |
| mid200, 10 days | 128 (1 node) | 370 |
| nc200 (1792 x 2304 points), 10 / 18 days | 1,792 (14 nodes) | 7,200 to 9,700 / 12,900 to 17,500 |

Expanse sets aside the hours of the whole time limit when a job is submitted and returns what is not used. A job whose limit asks for more than the balance is refused.
Expanse charges whole nodes of 128 cores. Its longest job is 48 hours.

## Steps
```
git clone https://github.com/zhazorken/hatteras-200m-roms.git hatteras && cd hatteras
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

**Python packages.** `module purge` in `env.sh` removes any Python module, so `scripts/00_python.sh` makes a private one in `$WORK/pyenv`.
**Interactive job for steps 02 to 05.** They need memory: up to about 40 GB for 600 m and 60 to 100 GB for nc200.
```
srun -p compute -N 1 -n 1 --mem=0 -t 08:00:00 -A YOUR_ACCOUNT --pty bash
```
If compute nodes cannot reach the internet, run 01 and 03 on a login node. This has not been checked.

For the proposal-quality route, run `02c_rerun_2km_original.sh` after step 2 (see the top of this page). `02b` rebuilds a similar 2 km case with the current ROMS version, for use only if the original source is lost.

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
Cost of the results set after the 2 km rerun: about 16,000 to 21,000 core-hours (600 m 3,100, nc200 12,900 to 17,500).

Why a long spin-up: one day after its start the 600 m run still looks like interpolated 2 km fields. de Marez et al. (2020) spun up a 150 to 300 m Gulf Stream nest for 4 days.

## First 600 m and 200 m jobs
`config.expanse.sh` is set for these: `DAYS=1`, `SPINUP_DAYS=0.75`, `TILES_600=16x16` (2 nodes, the debug limit), `mid200`.
Run steps 03 and 04, then in the case folder `sbatch -p debug -t 00:30:00 run.sl`. If 30 minutes is too short, use `-p compute -t 02:00:00`.
Look for `MAIN: DONE` in the log and check that `grep '### ERROR'` finds nothing: ROMS prints `MAIN: DONE` after some failures too. Then run 05 and submit `mid200` the same way. Delete the case folders and restore the settings afterwards.
Do not shorten these further: the 200 m run needs edge data from before its start, and `DAYS=0.5` with `SPINUP_DAYS=0.25` fails for that reason.
Note the time per step in this log: all core-hours here scale with it.

## The 600 m results run
```
cp scripts/config.results.sh scripts/config.sh     # 43 days, real depths, full 200 m grid later
sbatch -A cla342 scripts/prep_600m.sl              # must end in PREP DONE
cd $WORK/runs/NC600 && sbatch -t 12:00:00 run.sl
```
The job moves the earlier test to `runs/NC600_test`, builds the grids with SRTM15 depths, fetches 45 days of winds and builds the case. It can be submitted again: finished winds are kept.
With SRTM15 the saved 2 km edge data stay valid: the edge positions are the same as with provisional depths (checked 24 December 2026).

## Sections for the exchange analysis
`SECTIONS=yes` (set in `config.results.sh`) saves temperature, salinity and velocity at all depths every 30 minutes along the 30, 50, 100 and 200 m isobaths and on 8 lines across the shelf. On isobaths, `v` is the flow onto the shelf.
It also saves a 16 km line across the slope through each PEACH mooring (`morA1` ... `morP7`, positions in `tools/peach_sites.csv`) and the repeated glider track (`glider`). The current-meter positions there are good to about 2 km: compare at the point of the line whose depth matches the mooring. The 600 m edges start in spring, so compare from about 6 May on.
To add them to a case that is already built, before submitting: `python tools/make_sections.py $WORK/runs/NC600`. Nothing needs compiling again.
After the run: `python tools/join_sections.py $WORK/runs/NC600`. About 48 GB each for the 43-day 600 m run and the 18-day 200 m run.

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
python tools/join_floats.py FOLDER          # drifting floats, if the run had any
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

## Extending the controls to 23 June 2018
The largest shelf-water export seen by the PEACH gliders came around 15 June 2018, after the first runs end.
1. `bash scripts/02d_extend_2km.sh`, then submit `runs/EC2K_ext`. About 425 core-hours, 50 minutes. It continues from the 11 June restart file and can run beside the 600 m run.
2. When `NC600` and `EC2K_ext` have both finished: `sbatch -A cla342 scripts/06_extend_600m.sl`, then submit `runs/NC600_ext`. About 800 core-hours. It continues from 12 June.
Do not delete `*_rst.*` files in `EC2K/out` or `NC600/out` before that. A continued run is not identical bit for bit to an unbroken one: in tests, temperature differed by about 0.002 C (rms) after an hour at 2 km.

## The blow-up of 11 May 2018 and the least depth

The first 600 m run blew up at 13:40 on 11 May 2018 in 5 m of water in the mouth of Chesapeake Bay. With 100 levels a layer there is about 5 cm thick, so weak vertical flow crosses a layer in one step.
`bash scripts/07_replay_shallow.sh` restarts that run from its last restart file with a least depth of 8 m, to 00:00 on 12 May. It builds `runs/NC600_h8` and leaves `runs/NC600` alone. A pass means only that this event no longer stops the run.
New grids from script 02 use `HMIN` (8 m by default) for both the 600 m and the 200 m grid. All estuaries that were open stay open.

## The 2 km run from GLORYS
In the first 2 km run (`EC2K`) the Gulf Stream leaves the slope near 34 N. At 35.1 N its core is on average 285 km east of the 200 m isobath, and the mean current at PEACH moorings A6 and A8 is near zero (observed over all depths: 0.55 and 0.39 m/s). It was already offshore on 1 May, so the 6 km start and edges are the likely cause. `EC2K_G` replaces those and nothing else but one switch.
1. `sbatch -A cla342 scripts/08_get_glorys.sh` (not on the login node, where memory is capped): downloads GLORYS (`cmems_mod_glo_phy_my_0.083deg_P1D-m`) and altimetry (`cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D`), then prints where each has the Gulf Stream. Go on only if they agree.
2. `sbatch -A cla342 scripts/09_rerun_2km_glorys.sl`: builds `runs/EC2K_G`. Weather stays IFS. GLORYS has no tides, so nine tidal lines fitted to the 6 km edge files are added to sea level and depth-mean flow at the edges. `ub_tune` is off, because it needs the internal-wave flux of a parent run.
   The tide of the 6 km run turned out to be weak: median M2 0.13, 0.13 and 0.29 m on the east, south and north edges, against 0.27, 0.28 and 0.40 m in TPXO. `sbatch -A cla342 scripts/10_tpxo_edges.sl` replaces it with TPXO, after checking TPXO against the gauges at Bermuda and Duck. Only this outermost grid takes its tide from TPXO. The 600 m and 200 m grids inherit theirs from their parents every 30 minutes and use no tidal potential.
3. In `runs/EC2K_G`: `sbatch test.sl`, then `python ~/hatteras/tools/check_2km.py . --test`, then `sbatch run.sl`. 63 days to 24 June: about 4 hours, 2,100 core-hours.
4. Before any nest: `python tools/gulf_stream_position.py $GRID_2KM "altimetry=$WORK/glorys/altimetry.nc" "GLORYS=$WORK/glorys/glorys_2018*.nc" "new=$WORK/runs/EC2K_G/out/*_rnd.*.nc" --every 12`
The original internal tides from the open ocean are not in this run. Internal tides made inside the 2 km domain are.

## Rivers
`sbatch -A cla342 scripts/11_rivers_2km.sl` builds `runs/EC2K_GR`: `EC2K_G` plus 14 rivers of Dai and Trenberth (`tools/rivers_2018.csv`, monthly, 2018), each spread over 2 to 6 coastal cells near its mouth. River water has salinity 1 and the GLORYS surface temperature near the mouth. Then `bash scripts/12_chain_2km.sh` sends the test, the long run and the Gulf Stream check.
- Months missing in 2018 use the 1979 to 2018 mean. For the Delaware, Pee Dee and Santee that is all of 2018.
- Albemarle and Pamlico Sounds are not in the grid. The Roanoke enters at Oregon Inlet; the Neuse and Tar are left out (no usable gauge in the data set).
- The first 2 km run (`EC2K`) had no rivers of its own, but its start from the 6 km run had salinity near 1 in the middle of Chesapeake Bay, fresher than the upper bay, and below 0 near the mouth. That water crossed the west edge of the 600 m grid, where both 600 m runs blew up on 11 May. The start from GLORYS replaces it.
- `RIVERS=yes` adds to the 600 m and 200 m grids the rivers whose mouths lie at least 8 km inside them: the Roanoke and the Cape Fear. The others reach them through their edges, from the parent run.

## Status, 26 December 2026
`EC2K_GR` ran all 63 days. Core of the Gulf Stream east of the 200 m isobath at 35.1 N: 41 km on 1 to 8 May (altimetry 37) and 77 km on 10 to 23 June (altimetry 47). At 35.6 N: 97 and 115 km (altimetry 64 and 50). First 600 m stage: `sbatch scripts/prep_600m.sl`, then `bash scripts/13_stage_600m.sh`, 12 days, past the place and time of the two blow-ups.

## Status, 27 December 2026
The first 12 days of the 600 m run finished (2 h 20 min, 384 cores, 0.484 s a step, about 900 core-hours), past the place and time of the two blow-ups.
1. `sbatch -A cla342 scripts/15_look_600m.sl` compares the position of the Gulf Stream with the parent run and altimetry and lists the largest Courant numbers.
2. `bash scripts/14_continue_600m.sh 2018-06-13` builds `runs/NC600_b` from the restart of 13 May, on the inputs already made. About 6 hours and 2,300 core-hours. Restarts come every 2 days, so a crash loses at most 2 days.
With 384 processors the pieces are numbered 000 to 383: look for `*.000.nc`, not `*.0.nc`.
`sbatch -A cla342 scripts/16_meanders_2km.sl` counts Gulf Stream meanders in the 2 km run, follows them along the slope and compares the surface flow across the 100 m isobath with meander phase and wind. Surface flow only: the transport over the full depth needs the sections of the 600 m run.
First result (2 km, 51 days, surface only): 4 to 7 crests over 10 km at each place; the edge moves from A8 to A6 (50 km) in 27 h, PEACH 25 h over 54 km. Surface flow across the 100 m isobath has no significant meander phase in any sector, and off Carolina it follows the cross-shelf wind (r = -0.76) more than the edge of the stream (r = -0.43). `sbatch -A cla342 scripts/17_depth_exchange_2km.sl` repeats the comparison for the upper 20 m, the water below, and the full depth.

## Status, 1 January 2027
The 600 m run is complete to 13 June: `NC600` (1 to 13 May) and `NC600_b` (13 May to 13 June, 6 h 8 min, no blow-up).
- 2 km result at depth: off Carolina, water leaves the shelf just before each crest and returns behind it (full depth, p = 0.02; 0.07 without 14 to 29 May). Averaged over 100 km the meanders explain 50% of the daily changes and the wind 17%; over the whole sector the meanders cancel.
- `sbatch -A cla342 scripts/18_meanders_600m.sl` repeats it at 600 m. The 200 m run (proposed 12 to 30 May) waits for that.
- 600 m result: off Carolina the same meander timing as at 2 km (strongest offshore flow 57 to 59 degrees before the crest). The event of 14 to 29 May holds 64% of the variance; without it the timing is not significant (p = 0.71). The edge of the stream stays near altimetry until about 27 May and then sits too far offshore.
- Movies: once `pip install matplotlib cmocean imageio-ffmpeg` on a login node, then `sbatch -A cla342 scripts/19_movies.sl`. They go to `$WORK/movies`.

## 200 m grid with the sounds open, 1 January 2027
`tools/prep/open_sounds.py` opens Pamlico, Croatan, the eastern end of Albemarle and the inlets in the 200 m grid, with depths from NOAA's coastal relief model (`$WORK/crm_nc.nc`, cut from crm_vol2.nc). Least depth 3 m. The outer cells are unchanged, so the edge data of the 600 m run fit. This grid is meant for the paper run too, if the short run holds.
1. `bash scripts/23_get_salinity.sh` (login node): salinity observed in the sounds, from the Water Quality Portal and the ModMon stations. Without it the start is an idealized pattern.
2. `sbatch -A cla342 scripts/20_prep_sounds.sl` builds `runs/NC200S`: 20 to 26 May 2018, 40 levels, 256 processors. The Neuse and Tar flows are round values.
3. Test of 6 h 15 min: in `runs/NC200S`, `sbatch run.sl` (debug, 2 nodes). Restart files every 3 hours.
4. More pieces in the debug queue: `bash scripts/24_next_200m.sh debug`, then submit as it says. Repeat after each one ends.
5. One long run to the end: `bash scripts/24_next_200m.sh 2018-05-26`, then submit as it says. Restart files once a day.
6. Movies of all pieces, inside the 600 m and 2 km runs: `sbatch -A cla342 scripts/21_movies_sounds.sl`.

Edges: in the 600 m run the Gulf Stream no longer meets that of the 2 km run at the northern edge from about 31 May, and false eddies form there. Keep the 200 m run to 12 to 30 May and leave the outer 30 km out of the analysis.

The open-sounds 200 m case has a damping band of 60 cells (12 km, viscosity falling from 20 m2/s to 0) along the parts of the edge that are water (`tools/sponge_file.py`). Along the Carolina side, where the sounds end at a wall, there is none.

Spin-up behind the inflow edge: `sbatch -A cla342 scripts/25_inflow_spinup.sl` (600 m against 2 km), later `... 25_inflow_spinup.sl 200` (200 m against 600 m). It shows how far from the south edge the small scales reach a steady ratio to the parent. Along the shelf break the 600 m run has 81 km before the 200 m nest begins; A8 is 238 km, A6 292 km and Cape Hatteras 304 km into the nest. Until this is known, leave the first 100 to 150 km of the nest out of any result on small scales.

The sounds first started with the temperature of the nearest sea water (Albemarle 18 C beside Pamlico 24 to 25 C). `bash scripts/26_sounds_temperature.sh` puts observed values into the start files of a run that is still waiting (NC200S_c, 20 May 15:00). Temperature in the sounds before that time is not usable. The paper run should have this from the start.

2 January: NC200S_c blew up at day 6717.06 (23 May 01:28), steps of 25 s with 50 fast steps. Between 00:00 and 01:00 ripples from cell to cell came onto the shelf from the Gulf Stream side (east of 75.2 W, 35.2 N): most likely a time step that is too long there, not the inlets or the sounds. Where it began: `python tools/find_noise.py RUN GRID`. `bash scripts/24_next_200m.sh 2018-05-26 retry 15 36` goes on from the last restart file with steps of 15 s and fast steps of 0.42 s. The paper run needs the shorter step too.
