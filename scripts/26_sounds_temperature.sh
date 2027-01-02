#!/bin/bash
# Observed temperature in the sounds, in the start files of the 200 m run that is waiting. A minute or two, login node. The waiting job need not be submitted again.
#   bash scripts/26_sounds_temperature.sh [CASE]      CASE: NC200S_c
set -eo pipefail; source "$(dirname "$0")/env.sh"; C="$WORK/runs/${1:-NC200S_c}"
squeue -h -u "$USER" -n "$(basename "$C")" -t R -o %j 2>/dev/null | grep -q . && { echo "STOP: $(basename "$C") is running"; exit 1; }
python "$HATTERAS_REPO/tools/prep/sounds_temperature.py" "$C" "$WORK/grids/nc200s_grd.nc"
