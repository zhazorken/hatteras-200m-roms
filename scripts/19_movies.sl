#!/bin/bash
# Movies of the hourly surface fields of the 600 m run in its 2 km parent, into $WORK/movies.   sbatch -A cla342 scripts/19_movies.sl [NAMES]
# Once, before: pip install matplotlib cmocean imageio-ffmpeg. NAMES, with commas: see python tools/make_movies.py -h. All of them without it.
# Movies that exist are skipped: if the time runs out, submit it again.
#SBATCH -J movies
#SBATCH -p debug
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --mem=64G
#SBATCH -t 00:30:00
#SBATCH -o movies.%j.out
set -eo pipefail; cd "${SLURM_SUBMIT_DIR:-.}"; source scripts/env.sh; export OMP_NUM_THREADS=1 MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_$USER"
python tools/make_movies.py "$WORK/movies" --nest "$WORK/grids/nc600_grd.nc" "$WORK/runs/NC600/out/*_rnd.*.nc,$WORK/runs/NC600_b/out/*_rnd.*.nc" --parent "$GRID_2KM" "$WORK/runs/${CASE_2KM:-EC2K}/out/*_rnd.*.nc" --jobs 32 ${1:+--only "$1"}
ls -lh "$WORK"/movies/*.mp4
