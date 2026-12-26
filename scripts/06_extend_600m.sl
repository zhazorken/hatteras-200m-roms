#!/bin/bash
# Continues the 600 m run from its last restart file: winds, edges and the case NC600_ext.   sbatch -A cla342 scripts/06_extend_600m.sl [END]
# Run it after NC600 and EC2K_ext have finished. END defaults to 2018-06-23. It submits nothing itself.
#SBATCH -J ext600
#SBATCH -p shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 06:00:00
#SBATCH -o ext600.%j.out
set -eo pipefail; cd "${SLURM_SUBMIT_DIR:-.}"; source scripts/env.sh; P="$HATTERAS_REPO/tools"; END=${1:-2018-06-23}; A="$WORK/runs/NC600"; X="$WORK/runs/NC600_ext"; g="$WORK/grids/nc600_grd.nc"
stop(){ echo "STOP: $*"; exit 1; }
[ "${CASE_2KM:-EC2K}" != EC2K ] || [ -n "$(ls "$WORK"/runs/EC2K_ext/out/*_ext.*.nc 2>/dev/null)" ] || stop "no edge data in runs/EC2K_ext: run scripts/02d_extend_2km.sh and its job first"
read -r T0 T1 < <(python "$P/extend_case.py" "$A" "$X" "${EXT_TO:-$END}"); [ -n "$T1" ] || stop "nothing was built"
FROM=$(date -d "2000-01-01 +$(python -c "print(int($T0))") days" +%F); TO=$(date -d "$END +1 day" +%F); W="$WORK/forcing/nc600_bulk_${FROM}_$TO.nc"
if [ ! -s "$W" ]; then echo "== winds $FROM to $TO"; rm -f "$W.part.nc"
 if [ "$WINDS" = conus404 ]; then python "$P/prep/conus404.py" "$g" "$W.part.nc" "$FROM" "$TO" ${WIND_SRC:+--src "$WIND_SRC"}; else python "$P/prep/make_forcing.py" era5 "$g" "$W.part.nc" "$FROM" "$TO" ${WIND_SRC:+--src "$WIND_SRC"}; fi
 mv "$W.part.nc" "$W"; fi
cp "$W" "$X/input/frc.nc"
EX=("$WORK/runs/${CASE_2KM:-EC2K}"/out/*_ext.*.nc); [ "${CASE_2KM:-EC2K}" = EC2K ] && EX+=("$WORK"/runs/EC2K_ext/out/*_ext.*.nc)      # the runs from GLORYS already reach 24 June
echo "== edges"; python "$P/prep/join_boundary.py" grid600 "$X/input/bry_p.nc" "${EX[@]}" --days "$(python -c "print($T0-2)")" "$T1"
python "$P/prep/edge_levels.py" "$g" "$X/input/bry_p.nc" "$X/input/bry.nc" "$(python -c "import json;print(json.load(open('$X/case.json'))['N'])")" 5 2 300; rm -f "$X/input/bry_p.nc"
python "$P/prep/conserve_volume.py" "$g" "$X/input/bry.nc" --window 25
read -r nx ny < <(python -c "import json;print(*json.load(open('$X/case.json'))['tiles'])")
(cd "$X/input" && for f in frc bry; do partit $nx $ny $f.nc > partit.log 2>&1; n=$(ls $f.*.nc | grep -cE "^$f\.[0-9]+\.nc$"); echo "split $f: $n pieces"; [ "$n" = $((nx*ny)) ] || { cat partit.log | tail -3; exit 1; }; done) || stop "splitting failed"
python - "$X" "$T0" "$T1" <<'Q' || stop "the inputs are not right"
import sys,numpy as np
from netCDF4 import Dataset
X,a,b=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]); bad=0
for f,v,tn in(('frc','uwnd','time'),('bry','temp_east','bry_time')):
    d=Dataset(f'{X}/input/{f}.nc'); v=v if v in d.variables else next(k for k in d.variables if k.startswith('temp_')); tn=next((k for k in(d[v].dimensions[0],tn,'bulk_time') if k in d.variables)); t=np.asarray(d[tn][:],float); g=np.diff(t); ok=t[0]<=a+1e-9 and t[-1]>=b-1e-9 and (g>0).all() and g.max()<1.5*np.median(g) and np.isfinite(np.asarray(d[v][-1])).all(); bad+=not ok
    print(f'  {f}: day {t[0]:.4f} to {t[-1]:.4f}, every {np.median(g)*1440:.0f} min'+('' if ok else '  PROBLEM'))
sys.exit(bad>0)
Q
sed -i 's/^#SBATCH -t .*/#SBATCH -t 04:00:00/; s/^#SBATCH -J .*/#SBATCH -J NC600_ext/' "$X/run.sl"
echo READY; echo "Submit with:  cd $X && sbatch run.sl"
