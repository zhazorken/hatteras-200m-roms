#!/bin/bash
# Grids and the 2 km rerun case, on one shared node. From the repository folder:   sbatch -A YOUR_ACCOUNT scripts/prep_2km.sl
#SBATCH -J prep2km
#SBATCH -p shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 02:00:00
#SBATCH -o prep2km.%j.out
set -e; cd "$SLURM_SUBMIT_DIR"
bash scripts/02_make_grids.sh
bash scripts/02c_rerun_2km_original.sh
echo "PREP DONE"
