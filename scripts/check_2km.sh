#!/bin/bash
# bash scripts/check_2km.sh --test   after test.sl        bash scripts/check_2km.sh --done   after run.sl
# Add --old FILE to compare with an hourly surface file (eastcoast_rnd.*.nc) of the August 2025 run.
source "$(dirname "$0")/env.sh"; python "$HATTERAS_REPO/tools/check_2km.py" "$WORK/runs/${CASE_2KM:-EC2K}" "$@"
