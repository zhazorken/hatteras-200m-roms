#!/bin/bash
# Adds rivers to the 2 km run.   sbatch -A cla342 scripts/11_rivers_2km.sl          builds $WORK/runs/EC2K_GR from runs/EC2K_G and submits nothing
# 14 rivers of Dai and Trenberth (tools/rivers_2018.csv, monthly 2018), river water at the GLORYS surface temperature and salinity 1. All else as EC2K_G.
#SBATCH -J rivEC2KG
#SBATCH -p debug
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 00:30:00
#SBATCH -o rivEC2KG.%j.out
set -e; cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"; source scripts/env.sh; set -o pipefail
die(){ echo "STOP: $*"; exit 1; }
A="$WORK/runs/EC2K_G"; X="$WORK/runs/EC2K_GR"; R="$WORK/roms2km"; O="$WORK/glorys"; B=2018-04-22; END=${END_2KM:-2018-06-24}
[ -s "$A/setup.txt" ] && [ -s "$A/input/glorys_bry2d.nc" ] || die "$A is not built (scripts 09 and 10)"
[ -z "$(ls -A "$X/out" 2>/dev/null)" ] || die "$X/out holds output. Move it away first."
mkdir -p "$X/input" "$X/out" "$X/out_test"
for f in "$A"/*.opt "$A"/*.F "$A/Makefile" "$A"/case.in "$A"/test.in "$A"/run.sl "$A"/test.sl "$A/setup.txt"; do cp "$f" "$X/"; done
for f in "$A"/input/*; do b=$(basename "$f"); case $b in eastcoast_gridP.*|*.log) ;; *) ln -sfn "$(realpath "$f")" "$X/input/$b";; esac; done
echo "== rivers"; python "$HATTERAS_REPO/tools/prep/add_rivers.py" "$GRID_2KM" "$A/input/eastcoast_gridP.*.nc" "$X/river_files" "$B" "$END" --glorys "$O/glorys_2018*.nc" | tee "$X/rivers.txt"
n=$(sed -n 's/^NRIV //p' "$X/rivers.txt"); [ "${n:-0}" -gt 0 ] || die "no river reached the grid"
mv -f "$X"/river_files/eastcoast_gridP.*.nc "$X/input/"; mv -f "$X/river_files/rivers.nc" "$X/input/rivers.nc"
for f in "$X"/input/eastcoast_gridP.*.nc; do p=${f#*gridP.}; ln -sfn rivers.nc "$X/input/rivers.$p"; done      # rivers are not split: every processor reads the same small file
sed -i -E "s/(river_source *= *)\.false\./\1.true./; s/(nriv *= *)[0-9]+/\1$n/" "$X/river_frc.opt"; grep -q 'river_source *= *\.true\.' "$X/river_frc.opt" && grep -qE "nriv *= *$n( |$)" "$X/river_frc.opt" || die "could not switch the rivers on"
for f in case.in test.in; do sed -i 's#^\( *\)input/glorys_bry3d.nc#\1input/rivers.nc\n&#' "$X/$f"; [ "$(grep -c 'input/rivers.nc' "$X/$f")" = 1 ] || die "could not add the river file to $f"; done
echo "== building"; (cd "$X" && PATH="$R/Tools-Roms:$PATH" ROMS_ROOT="$R" ${MAKE_2KM:-make} > make.log 2>&1) || true
[ -x "$X/roms" ] || { grep -iE "error|undefined|not found" "$X/make.log" | head; die "the build failed: $X/make.log"; }
python "$HATTERAS_REPO/tools/check_2km.py" "$X" "$GRID_2KM" --days $(( ($(date -d "$END" +%s)-$(date -d "$B" +%s)+7200)/86400 ))
python - "$GRID_2KM" "$X/input/glorys_ini.nc" <<'P' || true
import sys,numpy as np
from netCDF4 import Dataset
g=Dataset(sys.argv[1]); s=Dataset(sys.argv[2])['salt'][0,-1]; o=(g['lon_rho'][:]+180)%360-180; a=g['lat_rho'][:]; w=g['mask_rho'][:]>0
print('Surface salinity at the start: '+', '.join('%s %.1f (%.1f to %.1f)'%(n,s[b].mean(),s[b].min(),s[b].max()) for n,b in {n:w&(o>x0)&(o<x1)&(a>y0)&(a<y1) for n,(x0,x1,y0,y1) in {'upper Chesapeake':(-76.6,-76,38.6,39.6),'middle':(-76.45,-75.75,37.6,38.4),'mouth':(-76.3,-75.95,36.9,37.2),'Delaware Bay':(-75.6,-75,38.85,39.5)}.items()}.items() if b.any()))
P
echo "Next:  bash scripts/12_chain_2km.sh"
