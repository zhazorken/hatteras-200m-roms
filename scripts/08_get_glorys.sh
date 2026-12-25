#!/bin/bash
# Downloads GLORYS (ocean reanalysis) and satellite altimetry for the 2 km domain, then shows where each puts the Gulf Stream.
#   sbatch -A cla342 scripts/08_get_glorys.sh        about 3 GB. Send it again if it stops: finished files are kept.
# Not on a login node: memory is capped there and the download dies with "Unable to allocate".
# First time only: bash scripts/08_get_glorys.sh on the login node installs the toolbox, then type your own login (it is saved in your home folder):
#   $WORK/cmenv/bin/copernicusmarine login
#SBATCH -J getGLORYS
#SBATCH -p shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 03:00:00
#SBATCH -o getGLORYS.%j.out
set -e; [ -z "$SLURM_JOB_ID" ] || cd "$SLURM_SUBMIT_DIR"; [ -f scripts/env.sh ] || cd "$(dirname "$0")/.."; source scripts/env.sh
V="$WORK/cmenv"; O="$WORK/glorys"; END=${END_2KM:-2018-06-24}; mkdir -p "$O"
export DASK_NUM_WORKERS=4 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MALLOC_ARENA_MAX=2      # few threads: each one takes memory
[ -x "$V/bin/copernicusmarine" ] || { echo "installing the Copernicus Marine toolbox in $V"; python -m venv "$V"; "$V/bin/pip" install -q --upgrade pip; "$V/bin/pip" install -q copernicusmarine; }
CM=${COPERNICUS:-$V/bin/copernicusmarine}
[ -n "$COPERNICUS" ] || "$CM" login --check-credentials-valid > "$O/login.log" 2>&1 || { tail -3 "$O/login.log"; echo "STOP: the Copernicus login could not be checked (message above). If you have not logged in yet, type:   $V/bin/copernicusmarine login      If it speaks of a connection or timeout, this node cannot reach the internet: tell Claude."; exit 1; }
[ -n "$SLURM_JOB_ID" ] || { echo "Login works. Now send the download as a job:   sbatch -A $ACCOUNT scripts/08_get_glorys.sh"; exit 0; }
get(){ # name dataset start end options
 [ -s "$O/$1.nc" ] && { echo "$1.nc exists"; return; }; rm -f "$O/part_$1.nc"
 "$CM" subset -i "$2" -t "$3T00:00:00" -T "$4T00:00:00" -x -84 -X -55 -y 19.5 -Y 44.2 "${@:5}" -o "$O" -f "part_$1.nc" > "$O/$1.log" 2>&1 || { tail -5 "$O/$1.log"; echo "STOP: the download of $1 failed (log: $O/$1.log)"; exit 1; }
 mv "$O/part_$1.nc" "$O/$1.nc"; echo "$1.nc $(du -h "$O/$1.nc" | cut -f1)"; }
get altimetry cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D 2018-04-20 "$(date -d "$END +2 days" +%F)" -v adt -v ugos -v vgos
a=2018-04-20; last=$(date -d "$END +2 days" +%F)
while [[ ! $a > $last ]]; do b=$(date -d "$a +7 days" +%F); [[ $b > $last ]] && b=$last
 get "glorys_$a" cmems_mod_glo_phy_my_0.083deg_P1D-m $a $b -v thetao -v so -v uo -v vo -v zos -z 0 -Z 6000; a=$(date -d "$b +1 day" +%F); done
echo; python "$HATTERAS_REPO/tools/gulf_stream_position.py" "$GRID_2KM" "altimetry=$O/altimetry.nc" "GLORYS=$O/glorys_2018*.nc" "old_2km=$WORK/runs/EC2K/out/*_rnd.*.nc" --days "$START" "$END" --every 12
echo "GLORYS should agree with the altimetry. If it does:   sbatch -A $ACCOUNT scripts/09_rerun_2km_glorys.sl"
