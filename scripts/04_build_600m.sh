#!/bin/bash
# 600 m Hatteras nest. Edges: 30-minute data if EXT_2KM is set, otherwise the 3-D files (daily averages: no tides).
# It saves edge data for BOTH 200 m grids, so one 600 m run serves mid200 and nc200.
source "$(dirname "$0")/env.sh"; source "$HATTERAS_REPO/scripts/lib.sh"; G="$WORK/grids"; E="$G/edata_600m_both.nc"
[ -f "$E" ] || { echo "missing $E: run 02_make_grids.sh"; exit 1; }
build_nest NC600 "$GRID_2KM" "$G/nc600_grd.nc" "$FILES_2KM" "$EXT_2KM" grid600 "$(bulk_file nc600)" "$TIDE_600" "$E" 100 "$TILES_600" 60 40 "$FEATURES_600"
