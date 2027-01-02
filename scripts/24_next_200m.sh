#!/bin/bash
# The next piece of the 200 m demonstration, from the newest restart file of the piece before. Submits nothing.
#   bash scripts/24_next_200m.sh debug            as many hours as fit the 30 minutes of the debug queue (restart files every 3 h)
#   bash scripts/24_next_200m.sh 2018-05-26       one long run to 00:00 of that day (restart files once a day; compiles again, a few minutes)
#   bash scripts/24_next_200m.sh 2018-05-26 retry 15 36 [VISC]     after a BLOWUP: from the last restart file with steps of 15 s, 36 fast steps in each, and, if
#                                                 given, a viscosity of VISC m2/s everywhere. Restart files every 12 hours. The first step is a forward step.
# Pieces: runs/NC200S, NC200S_b, NC200S_c and so on. Each continues exactly where the one before saved its last restart file.
set -eo pipefail; H="$(cd "$(dirname "$0")" && pwd)"; source "$H/env.sh"; W=${1:?debug, or the last day as 2018-05-26}; RETRY=${2:-}; NDT=${3:-15}; NNF=${4:-36}; NV=${5:-}; RST=86400
[ -z "$RETRY" ] || { [ "$RETRY" = retry ] && [ "$W" != debug ] || { echo "STOP: say it as  24_next_200m.sh 2018-05-26 retry 15 36"; exit 1; }; RST=43200; }; A=NC200S; B=
for s in "" _b _c _d _e _f _g _h _i _j _k; do [ -n "$(ls "$WORK/runs/NC200S$s/out/" 2>/dev/null | grep _rst -m1)" ] && { A=NC200S$s; B=; } || { [ -n "$B" ] || B=NC200S$s; }; done
[ -n "$(ls "$WORK/runs/$A/out/" 2>/dev/null | grep _rst -m1)" ] || { echo "STOP: no restart file yet in $WORK/runs/NC200S/out. Run the first test there."; exit 1; }
squeue -h -u "$USER" -o %j 2>/dev/null | grep -qx "$A" && { echo "STOP: $A is still running or waiting"; exit 1; }
[ -z "$(ls "$WORK/runs/$B/out" 2>/dev/null)" ] || { echo "STOP: $B/out holds output but no restart file: that piece did not get far enough. Look at its log, then move $WORK/runs/$B away."; exit 1; }
read -r SPS END < <(python - "$WORK/runs/$A" "$W" "$RETRY" <<'P'
import sys,re,glob,os,json; from netCDF4 import Dataset
A,w,again=sys.argv[1:]; j=json.load(open(A+'/case.json')); v=1.5
for f in sorted(glob.glob(A+'/*.out'),key=os.path.getmtime)[::-1]:
    t=open(f,errors='replace').read(); r=re.search(r'MPI_run_time\s*=\s*([\d.]+)',t)
    if 'BLOW' in t and not again: print('0 BLOWUP'); sys.exit()
    q=re.findall(r'^ +(\d+) +\d{4}\.\d+ ',t,re.M)
    if r: v=float(r[1])/(int(q[-1])-int(q[0])+1 if 'BLOW' in t and len(q)>1 else j['steps']); break
if w!='debug': print(f'{v:.3f} {w}'); sys.exit()
T=[float(Dataset(f)['ocean_time'][-1])/86400 for f in sorted(glob.glob(A+'/out/*_rst.*.nc')) if re.search(r'\.0+\.nc$',f)]; h=int(24*60/v*j['dt']/3600//3*3)      # whole 3 h pieces that fit in 24 minutes
if h<3: print(f'{v:.3f} SLOW'); sys.exit()
print(f'{v:.3f} {max(T)+h/24+10/1440:.6f}')
P
)
case "$END" in BLOWUP) echo "STOP: $A blew up. To go on from its last restart file with a shorter step: bash scripts/24_next_200m.sh 2018-05-26 retry 15 36"; exit 1;; SLOW) echo "STOP: at $SPS s a step, 3 hours do not fit in the debug queue. Give a last day instead of debug."; exit 1;; esac
echo "$A -> $B, $SPS s a step"; SEC_PER_STEP=$SPS bash "$H/14_continue_600m.sh" "$END" "$A" "$B" > "$WORK/next200.txt" || { cat "$WORK/next200.txt"; exit 1; }
grep -v '^READY' "$WORK/next200.txt"; C="$WORK/runs/$B"; cd "$C"
if [ "$W" = debug ]; then sed -i -E 's/^#SBATCH -p .*/#SBATCH -p debug/; s/^#SBATCH -t .*/#SBATCH -t 00:30:00/' run.sl
else sed -i -E 's/^#SBATCH -p .*/#SBATCH -p compute/' run.sl
 [ -z "$RETRY" ] || python - "$NDT" "$NNF" "$SPS" "$NV" <<'P'
import sys,re,json
dt,nf,v,nu=float(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4]; c=json.load(open('case.json')); n=round(c['steps']*c['dt']/dt); t=open('case.in').read()
t,k=re.subn(r'(NTIMES[^\n]*\n\s*)\d+(\s+)[\d.]+(\s+)\d+',lambda m:f'{m[1]}{n}{m[2]}{dt}{m[3]}{nf}',t); assert k==1
if nu: t,k=re.subn(r'(lateral_visc:[^\n]*\n\s*)[\d.]+',lambda m:m[1]+f'{float(nu)}',t); assert k==1
print(f"steps of {dt:g} s instead of {c['dt']:g}, {nf} fast steps of {dt/nf:.2f} s, {n} steps"+(f', viscosity {float(nu):g} m2/s' if nu else '')); assert dt/nf<=c['dt']/c['ndtfast']+1e-6,'STOP: the fast step would be longer than before'
c.update(steps=n,dt=dt,ndtfast=nf); json.dump(c,open('case.json','w'),indent=1); open('case.in','w').write(t); h=n*v/3600; w=min(48,1.25*h+.8); r=open('run.sl').read(); open('run.sl','w').write(re.sub(r'(?m)^#SBATCH -t .*',f'#SBATCH -t {int(w)}:{int(w%1*60):02d}:00',r)); print(f'about {h:.1f} hours and {h*256:.0f} core-hours at most, time limit {int(w)}:{int(w%1*60):02d}')
P
 sed -i -E 's/(output_period_rst *= *)[0-9.*]+/\1'$RST'/' ocean_vars.opt; grep -q "output_period_rst *= *$RST" ocean_vars.opt || { echo "STOP: the restart interval could not be set"; exit 1; }
 rm -f roms; mkdir -p Compile; make > make.log 2>&1 || true; [ -x roms ] || { echo "STOP: it did not compile, see $C/make.log"; exit 1; }; fi
[ "$W" = debug ] || cat >> run.sl <<'E'

# movies of all pieces so far, on the same nodes, also after a blow-up
(cd "$HATTERAS_REPO" && SLURM_SUBMIT_DIR="$HATTERAS_REPO" MOVIE_JOBS=24 bash scripts/21_movies_sounds.sl > "$WORK/movies_sounds.log" 2>&1 && echo MOVIES DONE || echo "movies failed, see $WORK/movies_sounds.log")
E
echo "READY. Submit with:  cd $C && sbatch run.sl"
