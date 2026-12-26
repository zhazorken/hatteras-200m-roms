#!/bin/bash
# Makes the built 600 m case stop early, on a restart, so that it can be checked before the rest is paid for.   bash scripts/13_stage_600m.sh [DAYS]
# DAYS (default 12) counts from the start and must be even: the run saves a restart every 2 days. Only NTIMES and the time limit change. Submits nothing.
set -e; source "$(dirname "$0")/env.sh"; C="$WORK/runs/NC600"; D=${1:-12}
[ -x "$C/roms" ] && [ -s "$C/case.json" ] || { echo "STOP: $C is not built (scripts/prep_600m.sl)"; exit 1; }
[ -z "$(ls -A "$C/out" 2>/dev/null)" ] || { echo "STOP: $C/out holds output. Move it away first."; exit 1; }
[ $((D%2)) = 0 ] && [ "$D" -ge 2 ] || { echo "STOP: DAYS must be an even number"; exit 1; }
python - "$C" "$D" "$START" <<'P'
import sys,re,json,math,os,shutil,datetime as dt
C,D,S=sys.argv[1],int(sys.argv[2]),sys.argv[3]; f=C+'/case.full.in'
if not os.path.exists(f): shutil.copy2(C+'/case.in',f); shutil.copy2(C+'/run.sl',C+'/run.full.sl')
t=open(f).read(); m=re.search(r'(NTIMES[^\n]*\n\s*)(\d+)(\s+)([\d.]+)',t); step=float(m[4]); n=round(D*86400/step)+30
if n>int(m[2]): raise SystemExit(f'STOP: the case is only {int(m[2])*step/86400:.1f} days long')
open(C+'/case.in','w').write(t[:m.start(2)]+str(n)+t[m.end(2):]); j=json.load(open(C+'/case.json')); j['steps']=n; json.dump(j,open(C+'/case.json','w'),indent=1)
cores=j['tiles'][0]*j['tiles'][1]; h=n*.5/3600; lim=math.ceil((h*1.2+.1)*6)/6; a=int(round(lim*60)); r=open(C+'/run.full.sl').read(); r,k=re.subn(r'(?m)^#SBATCH -t .*',f'#SBATCH -t {a//60:02d}:{a%60:02d}:00',r); assert k==1
open(C+'/run.sl','w').write(r); e=dt.date.fromisoformat(S)+dt.timedelta(D)
print(f'{n} steps: {S} to {e}, then 30 minutes more so that the restart is complete.\n{cores} cores, about {h:.1f} hours and {h*cores:.0f} core-hours. Time limit {a//60}:{a%60:02d}, so Slurm holds {a/60*cores:.0f} while it runs.')
P
echo "Submit with:  cd $C && sbatch run.sl"
