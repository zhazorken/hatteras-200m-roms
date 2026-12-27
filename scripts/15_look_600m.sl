#!/bin/bash
# Position of the Gulf Stream in the 600 m run, its parent and altimetry, and the largest Courant numbers.   sbatch -A cla342 scripts/15_look_600m.sl [FROM] [TO] [CASE]
# Defaults: 9 to 13 May 2018 (the first week is spin-up), NC600. Reads only.
#SBATCH -J look600
#SBATCH -p debug
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 00:30:00
#SBATCH -o look600.%j.out
set -eo pipefail; cd "${SLURM_SUBMIT_DIR:-.}"; source scripts/env.sh; F=${1:-2018-05-09}; T=${2:-2018-05-13}; C="$WORK/runs/${3:-NC600}"; g=tools/gulf_stream_position.py
echo "== 600 m"; python $g "$WORK/grids/nc600_grd.nc" "600m=$C/out/*_rnd.*.nc" "altimetry=$WORK/glorys/altimetry.nc" --days "$F" "$T" --every 12
echo "== its parent"; python $g "$GRID_2KM" "2km=$WORK/runs/${CASE_2KM:-EC2K}/out/*_rnd.*.nc" "altimetry=$WORK/glorys/altimetry.nc" --days "$F" "$T" --every 12
echo "== stability"; python tools/find_blowup.py "$C"
echo "LOOK DONE"
