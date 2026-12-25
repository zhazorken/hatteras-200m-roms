#!/bin/bash
# Continues the 2 km rerun from its last restart file, so that the nests can run longer.   bash scripts/02d_extend_2km.sh [END]
# END is the last day of the nests (default 2018-06-23); the 2 km run goes one day further. Builds $WORK/runs/EC2K_ext and submits nothing.
set -e; source "$(dirname "$0")/env.sh"; END=${1:-2018-06-23}; A="$WORK/runs/EC2K"; X="$WORK/runs/EC2K_ext"
read -r T0 T1 < <(python "$HATTERAS_REPO/tools/extend_case.py" "$A" "$X" "${EXT_TO:-$(date -d "$END +1 day" +%F)}"); [ -n "$T1" ] || { echo "STOP: nothing was built"; exit 1; }
python - "$X" "$T0" "$T1" <<'P'
import sys,re,glob,numpy as np
from netCDF4 import Dataset
X,a,b=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]); t=open(X+'/case.in').read(); bad=0
for kind,v in(('frc','uwnd'),('frc','swrad'),('bry','temp_')):
    T=[]
    for r in re.findall(rf'input/(\S*{kind}\S*)\.nc',t):
        for f in sorted(glob.glob(f'{X}/input/{r}.*.nc')):
            d=Dataset(f); k=next((x for x in d.variables if x.startswith(v)),None)
            if k: tv=next((x for x in(d[k].dimensions[0],'bry_time','time') if x in d.variables),None); T+=list(np.asarray(d[tv][:],float)); break
    ok=T and min(T)<=a and max(T)>=b; bad+=not ok; print(f'  {kind} {v}: day {min(T):.3f} to {max(T):.3f}'+('' if ok else f'  PROBLEM: the run needs {a:.3f} to {b:.3f}'))
print('NOT READY' if bad else 'READY'); sys.exit(bad>0)
P
sed -i 's/^#SBATCH -t .*/#SBATCH -t 01:30:00/' "$X/run.sl"
echo "Submit with:  cd $X && sbatch run.sl      Check after it:  python $HATTERAS_REPO/tools/check_2km.py $X --done"
