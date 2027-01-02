#!/bin/bash
# How far from its south edge does a nest need to make its own fine structure? Analysis of finished output, no model run.
#   sbatch -A cla342 scripts/25_inflow_spinup.sl              the 600 m run against its 2 km parent, 12 to 30 May
#   sbatch -A cla342 scripts/25_inflow_spinup.sl 200 [FROM] [TO]    the 200 m run against the 600 m run, by default 23 to 26 May (water needs 3 to 4 days to cross the nest)
#SBATCH -J spinup
#SBATCH -p shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 00:30:00
#SBATCH -o spinup.%j.out
set -eo pipefail; cd "${SLURM_SUBMIT_DIR:-.}"; source scripts/env.sh; export OMP_NUM_THREADS=1 MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_$USER"; R="$WORK/runs"; N600="$R/NC600/out/*_rnd.*.nc,$R/NC600_b/out/*_rnd.*.nc"
case ${1:-600} in
 600) python tools/inflow_spinup.py "$WORK/inflow_600m" --child "$WORK/grids/nc600_grd.nc" "$N600" --parent "$GRID_2KM" "$R/${CASE_2KM:-EC2K}/out/*_rnd.*.nc" --days "${2:-2018-05-12}" "${3:-2018-05-30}" --names "600 m,2 km" --jobs 8;;
 200) A=; for d in "$R"/NC200S "$R"/NC200S_?; do [ -z "$(ls "$d/out" 2>/dev/null | grep _rnd -m1)" ] || A="$A${A:+,}$d/out/*_rnd.*.nc"; done; [ -n "$A" ] || { echo "STOP: no 200 m output"; exit 1; }
  python tools/inflow_spinup.py "$WORK/inflow_200m" --child "$WORK/grids/nc200s_grd.nc" "$A" --parent "$WORK/grids/nc600_grd.nc" "$N600" --days "${2:-2018-05-23}" "${3:-2018-05-26}" --every 6 --names "200 m,600 m" --jobs 4;;
 *) echo "600 or 200"; exit 1;;
esac; echo "SPINUP DONE"
