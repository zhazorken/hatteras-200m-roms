#!/bin/bash
# Salinity observed in the sounds and rivers around the start of the 200 m run, into $WORK/sounds_salinity.csv. Login node, a minute or two.   bash scripts/23_get_salinity.sh
set -eo pipefail; source "$(dirname "$0")/env.sh"; python "$HATTERAS_REPO/tools/prep/get_salinity.py" "$WORK/sounds_salinity.csv" "$@"
