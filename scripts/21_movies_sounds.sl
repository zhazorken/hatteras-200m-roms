#!/bin/bash
# Movies of the 200 m demonstration with open sounds, into $WORK/movies_sounds.   sbatch -A cla342 scripts/21_movies_sounds.sl
# Faster, on half of a node:   MOVIE_JOBS=24 sbatch -A cla342 -c 64 --mem=200G scripts/21_movies_sounds.sl        The long runs of script 24 make these movies themselves when they end.
#SBATCH -J moviesS
#SBATCH -p debug
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 00:30:00
#SBATCH -o moviesS.%j.out
set -eo pipefail; cd "${SLURM_SUBMIT_DIR:-.}"; source scripts/env.sh; export OMP_NUM_THREADS=1 MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_$USER"; A=; for d in "$WORK"/runs/NC200S "$WORK"/runs/NC200S_?; do [ -z "$(ls "$d/out" 2>/dev/null | grep _rnd -m1)" ] || A="$A${A:+,}$d/out/*_rnd.*.nc"; done; rm -f "$WORK"/movies_sounds/*.mp4
python tools/make_movies.py "$WORK/movies_sounds" --inner "$WORK/grids/nc200s_grd.nc" "$A" --nest "$WORK/grids/nc600_grd.nc" "$WORK/runs/NC600_b/out/*_rnd.*.nc" --parent "$GRID_2KM" "$WORK/runs/${CASE_2KM:-EC2K}/out/*_rnd.*.nc" --jobs ${MOVIE_JOBS:-8}
ls -lh "$WORK"/movies_sounds/*.mp4
