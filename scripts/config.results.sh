# RESULTS settings on Expanse, account cla342.   cp scripts/config.results.sh scripts/config.sh
# 600 m: 1 May to 13 June 2018. 200 m: 26 May to 13 June. About 3,100 and 13,000 core-hours.
CLUSTER=expanse                 # expanse | sycamore | longleaf
ACCOUNT=cla342                  # Slurm account (Expanse only)
WORK=/expanse/lustre/projects/cla342/$USER/hatteras   # large files. Scratch is deleted after 90 days: keep originals elsewhere
START=2018-05-01                # must be on or after 22 April 2018 (start of the 2 km run)
DAYS=43
SPINUP_DAYS=25
# --- your existing files ---
IN2KM=/expanse/lustre/projects/cla342/pdamien/eastcoast     # inputs of the 2 km run, seen there on 22 December 2026
GRID_2KM=$IN2KM/eastcoast_grid.nc               # not the 126 MB one in ucla-roms/Work/eastcoast: its coast and depths differ from the run
GRID_600=$IN2KM/hatteras_grd.nc            # only its point positions are used
SRTM15=$WORK/SRTM15_V2.7.nc
FILES_2KM=    # joined 3-D 2 km output (his or avg) that starts on or before START
CASE_2KM=EC2K_GR                # parent run: starts from GLORYS, with rivers (scripts 08 to 12). EC2K, from the 6 km run, has the Gulf Stream far offshore
EXT_2KM=rerun                   # rerun = edges and start from the 2 km rerun (script 02c). Empty = daily fields in FILES_2KM (tests only)
TIDE_600=                       # tide files (docs/DATA.md); empty = no tidal potential
TIDE_200=
WINDS=conus404                  # conus404 | era5
WIND_SRC=                       # local file or store; empty = stream
RIVERS=yes                      # Dai and Trenberth rivers whose mouth lies inside the nest: Roanoke and Cape Fear (tools/prep/add_rivers.py)
HMIN=8                          # least depth, m. 5 m blew up the 600 m run at the mouth of Chesapeake Bay (11 May 2018)
# --- 200 m grid to run ---
CASE200=nc200
TILES_600=16x24
TILES_200=56x32
EXTRA_CASE="--his 86400"
FEATURES_600=avg,surface,pflux
FEATURES_200=dye,avg,surface,zslice,floats
SECTIONS=yes                    # full-depth sections along isobaths and across the shelf, every 30 minutes (tools/make_sections.py)
DYE_DEPTH=100                   # shelf dye = water that starts where the bottom is shallower than this, m. Empty = marked by salinity
