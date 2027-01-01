#!/bin/bash
# Continues the 600 m run from its last restart file, on the winds, edges and rivers already built for it.   bash scripts/14_continue_600m.sh [END] [OLD] [NEW]
# END defaults to the last day of the built case (config: START + DAYS). OLD=NC600, NEW=NC600_b. OLD is only read. Submits nothing.
# A restart is saved every 2 days, so a crash loses at most 2 days: there is no need to cut the rest into stages.
set -e; source "$(dirname "$0")/env.sh"; A="$WORK/runs/${2:-NC600}"; X="$WORK/runs/${3:-NC600_b}"; P="$HATTERAS_REPO/tools"
END=${1:-$(python -c "import datetime as d;print(d.date.fromisoformat('$START')+d.timedelta($DAYS))")}
read -r T0 T1 < <(python "$P/extend_case.py" "$A" "$X" "$END"); [ -n "$T1" ] || { echo "STOP: nothing was built"; exit 1; }
rm -f "$X/case.full.in" "$X/run.full.sl"
for f in "$A"/input/bry.*nc "$A"/input/frc.*nc; do ln -s "$(realpath "$f")" "$X/input/$(basename "$f")"; done
python - "$X" "$T0" "$T1" <<'P'
import sys,re,os,glob,json,math,numpy as np
from netCDF4 import Dataset
X,a,b=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]); j=json.load(open(X+'/case.json')); n=j['tiles'][0]*j['tiles'][1]; bad=0
use=sorted(set(re.findall(r'input/(\w+)\.nc',open(X+'/case.in').read())))
for f in use:
    k=sum(bool(re.search(rf'/{f}\.\d+\.nc$',q)) and os.path.exists(q) for q in glob.glob(f'{X}/input/{f}.*.nc')); bad+=k!=n; print(f'{f}: {k} of {n} pieces'+('' if k==n else '  PROBLEM'))
for f in('bry','frc'):
    d=Dataset(f'{X}/input/{f}.nc'); q=next(k for k in('bry_time','time','bulk_time') if k in d.variables); t=np.asarray(d[q][:],float); ok=t[0]<=a and t[-1]>=b-1e-6; bad+=not ok; print(f'{f}: day {t[0]:.3f} to {t[-1]:.3f}, the run needs {a:.3f} to {b:.3f}'+('' if ok else '  PROBLEM'))
if bad: raise SystemExit('STOP: the inputs are not complete')
h=j['steps']*float(os.environ.get('SEC_PER_STEP') or .485)/3600; lim=math.ceil((h*1.2+.1)*6)/6; m=int(round(lim*60)); r=open(X+'/run.sl').read()      # 0.484 s a step, measured on 384 cores
r,k=re.subn(r'(?m)^#SBATCH -t .*',f'#SBATCH -t {m//60:02d}:{m%60:02d}:00',r); assert k==1; r=re.sub(r'(?m)^#SBATCH -p debug','#SBATCH -p compute',r) if m>30 else r      # the debug queue stops at 30 minutes
r=re.sub(r'(?m)^#SBATCH -J .*','#SBATCH -J '+os.path.basename(X),r); open(X+'/run.sl','w').write(r)
print(f'{(b-a):.1f} days, {j["steps"]} steps: about {h:.1f} hours and {h*n:.0f} core-hours. Time limit {m//60}:{m%60:02d}, so Slurm holds {m/60*n:.0f} while it runs.')
P
echo "READY. Submit with:  cd $X && sbatch run.sl"
