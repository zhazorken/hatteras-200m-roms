#!/bin/bash
# Builds the 2 km run that starts from GLORYS and takes its edges from it.   sbatch -A cla342 scripts/09_rerun_2km_glorys.sl
# Same grid, IFS weather, code and options as runs/EC2K, which is only read. New: start and edge files (GLORYS, plus the tide of the 6 km run), and
# ub_tune off: it matches the internal waves that come in from a parent run, and daily means hold none. Builds $WORK/runs/EC2K_G and submits nothing.
#SBATCH -J prepEC2KG
#SBATCH -p shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o prepEC2KG.%j.out
set -e; cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"; source scripts/env.sh; set -o pipefail
die(){ echo "STOP: $*"; exit 1; }
A="$WORK/runs/EC2K"; X="$WORK/runs/EC2K_G"; R="$WORK/roms2km"; O="$WORK/glorys"; B=2018-04-22; END=${END_2KM:-2018-06-24}
[ -x "$A/roms" ] && [ -d "$R/src" ] || die "$A or $R is missing (script 02c makes them)"
[ -z "$(ls -A "$X/out" 2>/dev/null)" ] || die "$X/out holds output. Move it away first."
OLD=(${OLD_BRY:-$IN2KM/eastcoast_bry.2018*.nc}); [ -r "${OLD[0]}" ] || die "no old edge files (${OLD[0]})"; for f in "${OLD[@]}"; do [ -r "$f" ] || die "cannot read $f"; done
mkdir -p "$X/input" "$X/out" "$X/out_test"
for f in "$A"/*.opt "$A"/*.F "$A/Makefile" "$A"/*.in "$A"/*.sl; do cp "$f" "$X/"; done
for f in "$A"/input/*; do b=$(basename "$f"); case $b in *_bry.*|*ini2018*) ;; *) ln -sf "$(realpath "$f")" "$X/input/$b";; esac; done
sed -i -E 's/(ub_tune *= *)\.true\./\1.false./' "$X/sponge_tune.opt"; grep -q 'ub_tune *= *\.false\.' "$X/sponge_tune.opt" || die "could not switch ub_tune off"
python - "$A" "$X" "$B" "$END" <<'P' > "$X/setup.txt" || die "see above"
import sys,re,glob,datetime as d
from netCDF4 import Dataset
A,X,b,e=sys.argv[1:]; n=(d.date.fromisoformat(e)-d.date.fromisoformat(b)).days; t=open(A+'/case.in').read(); dt=float(re.search(r'NTIMES[^\n]*\n\s*\d+\s+([\d.]+)',t)[1]); L=re.search(r'S-coord:[^\n]*\n\s*(\S+)\s+(\S+)\s+(\S+)',t).groups()
old=re.search(r'initial:[^\n]*\n\s*\d+\s*\n\s*input/(\S+)\.nc',t)[1]; N=len(Dataset(sorted(glob.glob(f'{A}/input/{old}.*.nc'))[0]).dimensions['s_rho'])
for f in('case.in','test.in'):
    t=open(f'{A}/{f}').read(); k=re.findall(r'[ \t]*input/\S*_bry\S*\n',t); t=t.replace(k[0],'     input/glorys_bry3d.nc\n     input/glorys_bry2d.nc\n',1)
    for x in k[1:]: t=t.replace(x,'',1)
    t=t.replace(f'input/{old}.nc','input/glorys_ini.nc')
    if f=='case.in': t=re.sub(r'(NTIMES[^\n]*\n\s*)\d+',lambda m:m[1]+str(round(n*86400/dt)),t)
    open(f'{X}/{f}','w').write(t)
print(f"{N},{','.join(L)}")
P
LV=$(cat "$X/setup.txt"); echo "levels $LV, $B to $END"
sed -i -E 's/^#SBATCH -t .*/#SBATCH -t 05:30:00/' "$X/run.sl"      # EC2K_ext took 51 minutes for 13 days: about 4.1 hours for 63
echo "== building"; (cd "$X" && PATH="$R/Tools-Roms:$PATH" ROMS_ROOT="$R" ${MAKE_2KM:-make} > make.log 2>&1) || true
[ -x "$X/roms" ] || { grep -iE "error|undefined|not found" "$X/make.log" | head; die "the build failed: $X/make.log"; }
echo "== start and edge files"; python "$HATTERAS_REPO/tools/prep/glorys_to_2km.py" "$GRID_2KM" "$X/input" "$B" "$END" --glorys "$O/glorys_2018*.nc" --tide-from "${OLD[@]}" --levels "$LV"
read -r nx ny < <(sed -nE 's/.*NP_XI=([0-9]+), *NP_ETA=([0-9]+).*/\1 \2/p' "$X/param.opt")
cd "$X/input"; for f in glorys_ini glorys_bry3d glorys_bry2d; do partit "$nx" "$ny" $f.nc > partit.$f.log 2>&1 || true; n=$(ls | grep -cE "^$f\.[0-9]+\.nc$" || true); echo "$f: $n pieces"; [ "$n" = $((nx*ny)) ] || die "expected $((nx*ny)) (log: $X/input/partit.$f.log)"; done
python "$HATTERAS_REPO/tools/check_2km.py" "$X" "$GRID_2KM" --days $(( ($(date -d "$END" +%s)-$(date -d "$B" +%s)+7200)/86400 ))
echo "Next:  cd $X && sbatch test.sl       then, when it has ended well:  sbatch run.sl"
