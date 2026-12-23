#!/bin/bash
# Proposal-quality route: rerun the 2 km model with 600 m edge data saved every 30 minutes.
# Best: do it in the ORIGINAL 2 km case folder, so that only the edge output changes:
#   1. cp $WORK/grids/edata_2km_to_600m.nc into that folder's input
#   2. in its extract_data.opt set  do_extract = .true.  and extract_file = that file, then recompile
#   3. keep the original .in file (start 22 April 2018, dt 180, NDTFAST 80, 512 processes). Shorten NTIMES: 480 steps per day.
#   4. set EXT_2KM and FILES_2KM in config.sh to the new output
# The old code may read edata files differently from the current version: run one hour first, then
#   python tools/prep/join_boundary.py grid600 test.nc OUT/*_ext.*.nc
#
# If the original folder is gone, this builds an equivalent case with the current code (needs ini, bry, frc and tide files):
#
# KNOWN from the original case folder (Work/EastCoast2km): bry_tides=.false., pot_tides=.true., 10 constituents, no rivers,
#   edge tuning on (ub_tune), no edge data saved, restart files every 10 days (2, 12, 22 May; 1, 11 June). If one survives,
#   the rerun can start there instead of 22 April.
#
# TIDES: read "bry_tides" in the original tides.opt. If it is .true., or if you rebuild the edges from GLORYS or daily fields,
#   set TIDES_AT_2KM_EDGE=yes: otherwise no tide enters any grid. If the 6 km edge file is hourly and already tidal, leave it empty.
# RIVERS: read river_source in the original river_frc.opt. If the original run had rivers, set RIVERS_2KM=yes and supply that file.
# After the run: join the history (his) files with ncjoin and point FILES_2KM at those, not at daily averages.
set -e; source "$(dirname "$0")/env.sh"; mkdir -p "$WORK/runs"; cd "$WORK/runs"
python "$HATTERAS_REPO/tools/make_case.py" NC2K --grid "$GRID_2KM" --N 100 --theta 6,6,250 --tiles 32x16 --dt 180 --ndtfast 80 --days "${DAYS_2KM:-20}" \
  --on bulk,tidepot,isoneutral,extract,avg,surface${TIDES_AT_2KM_EDGE:+,tides}${RIVERS_2KM:+,rivers} --sponge 200 --ubind 0.2 --zob 0.02 --cluster "$CLUSTER" --account "$ACCOUNT" --build
cp "$WORK/grids/edata_2km_to_600m.nc" NC2K/input/edata.nc
[ -n "${TIDES_AT_2KM_EDGE:-}" ] || echo "WARNING: tides at the 2 km edges are off. That is right only if the 6 km edge file already holds them. See the top of this script."
echo "Put grd, ini, bry, frc (surface forcing) and tide files in $WORK/runs/NC2K/input, then: python $HATTERAS_REPO/tools/check_case.py $WORK/runs/NC2K --partition"
