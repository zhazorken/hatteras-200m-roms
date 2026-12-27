#!/bin/bash
# First look at Gulf Stream meanders and surface flow across the shelf break in the 2 km run.   sbatch -A cla342 scripts/16_meanders_2km.sl [FROM] [TO]
# Reads only. Writes meanders_2km.npz (a few MB, for figures) in $WORK. What it measures: python tools/meander_exchange.py -h
#SBATCH -J meand2k
#SBATCH -p debug
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 00:30:00
#SBATCH -o meand2k.%j.out
set -eo pipefail; cd "${SLURM_SUBMIT_DIR:-.}"; source scripts/env.sh; F=${1:-2018-05-01}; T=${2:-2018-06-24}; export OMP_NUM_THREADS=1
A=(); W="$(ls -t "$WORK"/forcing/nc600_bulk_2018-05-01_*.nc 2>/dev/null | head -1 || true)"; [ -z "$W" ] || A+=(--wind "$W"); [ ! -s "$WORK/glorys/altimetry.nc" ] || A+=(--altimetry "$WORK/glorys/altimetry.nc")
python tools/meander_exchange.py "$GRID_2KM" "$WORK/runs/${CASE_2KM:-EC2K}/out/*_rnd.*.nc" "$WORK/meanders_2km.npz" --days "$F" "$T" "${A[@]}"
