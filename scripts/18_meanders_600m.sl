#!/bin/bash
# The meander analysis of scripts 16 and 17 for the 600 m run (NC600 and its continuation NC600_b).   sbatch -A cla342 scripts/18_meanders_600m.sl [FROM] [TO]
# Reads only. Writes meanders_600m.npz and depth_exchange_600m.npz in $WORK.
#SBATCH -J meand600
#SBATCH -p shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 02:00:00
#SBATCH -o meand600.%j.out
set -eo pipefail; cd "${SLURM_SUBMIT_DIR:-.}"; source scripts/env.sh; F=${1:-2018-05-01}; T=${2:-2018-06-13}; export OMP_NUM_THREADS=1
A="$WORK/runs/NC600/out"; B="$WORK/runs/NC600_b/out"; G="$WORK/grids/nc600_grd.nc"; X=(); W="$(ls -t "$WORK"/forcing/nc600_bulk_2018-05-01_*.nc | head -1)"; X+=(--wind "$W"); [ ! -s "$WORK/glorys/altimetry.nc" ] || X+=(--altimetry "$WORK/glorys/altimetry.nc")
python tools/meander_exchange.py "$G" "$A/*_rnd.*.nc,$B/*_rnd.*.nc" "$WORK/meanders_600m.npz" --days "$F" "$T" --jobs 8 "${X[@]}"
echo; echo "=================== AT DEPTH"
python tools/depth_exchange.py "$G" "$A/*_avg.*.nc,$B/*_avg.*.nc" "$WORK/meanders_600m.npz" "$WORK/depth_exchange_600m.npz" --jobs 4
echo; echo "=================== POSITION, 13 May to $T"
python tools/gulf_stream_position.py "$G" "600m=$B/*_rnd.*.nc" "altimetry=$WORK/glorys/altimetry.nc" --days 2018-05-14 2018-06-12 --every 24
echo "600 M DONE"
