#!/bin/bash
# Surface forcing for both nests (one day longer than the run at the end).   bash scripts/03_forcing.sh [nc600]   names one grid only
set -e; source "$(dirname "$0")/env.sh"; source "$HATTERAS_REPO/scripts/lib.sh"; mkdir -p "$WORK/forcing"; END=$(last_day)
[ $# -gt 0 ] || set -- nc600 "$CASE200"
for g in "$@"; do o=$(bulk_file "$g"); [ -s "$o" ] && { echo "$o exists"; continue; }; t="${o%.nc}.part.nc"; rm -f "$t"
 if [ "$WINDS" = conus404 ]; then python "$HATTERAS_REPO/tools/prep/conus404.py" "$WORK/grids/${g}_grd.nc" "$t" "$(first_day $g)" "$END" ${WIND_SRC:+--src "$WIND_SRC"}
 else python "$HATTERAS_REPO/tools/prep/make_forcing.py" era5 "$WORK/grids/${g}_grd.nc" "$t" "$(first_day $g)" "$END" ${WIND_SRC:+--src "$WIND_SRC"}; fi
 mv "$t" "$o"; echo "ready: $o"; done
