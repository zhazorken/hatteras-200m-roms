#!/bin/bash
# Flow across the 100 m isobath at the surface and at depth in the 2 km run: meanders or wind? After script 16.   sbatch -A cla342 scripts/17_depth_exchange_2km.sl
# Reads the daily averages and $WORK/meanders_2km.npz. Writes depth_exchange_2km.npz in $WORK. What it measures: python tools/depth_exchange.py -h
#SBATCH -J depth2k
#SBATCH -p debug
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 00:30:00
#SBATCH -o depth2k.%j.out
set -eo pipefail; cd "${SLURM_SUBMIT_DIR:-.}"; source scripts/env.sh; export OMP_NUM_THREADS=1
[ -s "$WORK/meanders_2km.npz" ] || { echo "STOP: run scripts/16_meanders_2km.sl first"; exit 1; }
python tools/depth_exchange.py "$GRID_2KM" "$WORK/runs/${CASE_2KM:-EC2K}/out/*_avg.*.nc" "$WORK/meanders_2km.npz" "$WORK/depth_exchange_2km.npz" --jobs 8
