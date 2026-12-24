# Filled in for the first jobs on Expanse, account cla342.   cp scripts/config.expanse.sh scripts/config.sh
CLUSTER=expanse                 # expanse | sycamore | longleaf
ACCOUNT=cla342                  # Slurm account (Expanse only)
WORK=/expanse/lustre/projects/cla342/$USER/hatteras   # large files. Scratch is deleted after 90 days: keep originals elsewhere
START=2018-05-01                # must be on or after 22 April 2018 (start of the 2 km run)
# TEST settings (used below). For RESULTS change these five lines to:
#   DAYS=43  SPINUP_DAYS=25  CASE200=nc200  TILES_200=56x32  EXTRA_CASE="--his 86400"
#   and set EXT_2KM. The 600 m run then covers 1 May to 13 June 2018 and the 200 m run 26 May to 13 June.
DAYS=1                          # length of the 600 m run
SPINUP_DAYS=0.75                # days the 600 m run goes before the 200 m run starts
# --- your existing files ---
IN2KM=/expanse/lustre/projects/cla342/pdamien/eastcoast     # inputs of the 2 km run, seen there on 22 December 2026
GRID_2KM=$IN2KM/eastcoast_grid.nc               # not the 126 MB one in ucla-roms/Work/eastcoast: its coast and depths differ from the run
GRID_600=$IN2KM/hatteras_grd.nc            # only its point positions are used
SRTM15=                                         # empty = provisional depths. Set to the SRTM15 file before the results runs
FILES_2KM=    # joined 3-D 2 km output (his or avg) that starts on or before START
EXT_2KM=rerun                   # rerun = edges and start from the 2 km rerun (script 02c). Empty = daily fields in FILES_2KM (tests only)
TIDE_600=                       # tide files (docs/DATA.md); empty = no tidal potential
TIDE_200=
WINDS=conus404                  # conus404 | era5
WIND_SRC=                       # local file or store; empty = stream
# --- 200 m grid to run ---
CASE200=mid200                  # mid200 (102 km box, about 370 core-hours for 10 days) | nc200 (full)
TILES_600=16x16                 # first job, fits the debug queue. Then 16x24: 384 processes = 3 Expanse nodes
TILES_200=16x8                  # mid200: 128 processes = 1 node. For nc200 use 56x32 (1,792 = 14 nodes)
EXTRA_CASE=                     # extra make_case.py options for both nests, e.g. "--his 86400" for daily snapshots of nc200
FEATURES_600=avg,surface,pflux
FEATURES_200=dye,avg,surface,zslice,floats
