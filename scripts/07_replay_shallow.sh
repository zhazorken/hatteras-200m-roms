#!/bin/bash
# Short test: does a deeper least depth stop the blow-up of 11 May 2018?   bash scripts/07_replay_shallow.sh [HMIN] [END]
# Restarts NC600 from its last restart file on a copy of its grid with depth >= HMIN (default 8 m) and runs to END (default 2018-05-12).
# Builds $WORK/runs/NC600_hHMIN and submits nothing. The first hours adjust to the new depths: this tests stability, not the ocean.
set -e; source "$(dirname "$0")/env.sh"; H=${1:-8}; END=${2:-2018-05-12}; A="$WORK/runs/NC600"; X="$WORK/runs/NC600_h$H"; P="$HATTERAS_REPO/tools"
read -r T0 T1 < <(python "$P/extend_case.py" "$A" "$X" "$END"); [ -n "$T1" ] || { echo "STOP: nothing was built"; exit 1; }
rm -f "$X"/input/grd.*nc; python "$P/prep/shallow_fix.py" "$A/input/grd.nc" "$X/input/grd.nc" --hmin "$H"
for f in "$A"/input/bry.*nc "$A"/input/frc.*nc; do ln -s "$(realpath "$f")" "$X/input/$(basename "$f")"; done
read -r nx ny < <(python -c "import json;print(*json.load(open('$X/case.json'))['tiles'])")
(cd "$X/input" && partit "$nx" "$ny" grd.nc > partit.log 2>&1; for f in grd bry frc ini; do n=$(ls | grep -cE "^$f\.[0-9]+\.nc$"); echo "$f: $n pieces"; [ "$n" = $((nx*ny)) ] || { echo "STOP: expected $((nx*ny))"; exit 1; }; done)
sed -i "s/^#SBATCH -t .*/#SBATCH -t 01:00:00/; s/^#SBATCH -J .*/#SBATCH -J NC600_h$H/" "$X/run.sl"
echo READY; echo "Submit with:  cd $X && sbatch run.sl"
