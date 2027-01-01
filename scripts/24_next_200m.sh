#!/bin/bash
# The next piece of the 200 m demonstration, from the newest restart file of the piece before. Submits nothing.
#   bash scripts/24_next_200m.sh debug            as many hours as fit the 30 minutes of the debug queue (restart files every 3 h)
#   bash scripts/24_next_200m.sh 2018-05-26       one long run to 00:00 of that day (restart files once a day; compiles again, a few minutes)
# Pieces: runs/NC200S, NC200S_b, NC200S_c and so on. Each continues exactly where the one before saved its last restart file.
set -eo pipefail; H="$(cd "$(dirname "$0")" && pwd)"; source "$H/env.sh"; W=${1:?debug, or the last day as 2018-05-26}; A=NC200S; B=
for s in "" _b _c _d _e _f _g _h _i _j _k; do [ -n "$(ls "$WORK/runs/NC200S$s/out/" 2>/dev/null | grep _rst -m1)" ] && { A=NC200S$s; B=; } || { [ -n "$B" ] || B=NC200S$s; }; done
[ -n "$(ls "$WORK/runs/$A/out/" 2>/dev/null | grep _rst -m1)" ] || { echo "STOP: no restart file yet in $WORK/runs/NC200S/out. Run the first test there."; exit 1; }
squeue -h -u "$USER" -o %j 2>/dev/null | grep -qx "$A" && { echo "STOP: $A is still running or waiting"; exit 1; }
[ -z "$(ls "$WORK/runs/$B/out" 2>/dev/null)" ] || { echo "STOP: $B/out holds output but no restart file: that piece did not get far enough. Look at its log, then move $WORK/runs/$B away."; exit 1; }
read -r SPS END < <(python - "$WORK/runs/$A" "$W" <<'P'
import sys,re,glob,os,json; from netCDF4 import Dataset
A,w=sys.argv[1:]; j=json.load(open(A+'/case.json')); v=1.5
for f in sorted(glob.glob(A+'/*.out'),key=os.path.getmtime)[::-1]:
    t=open(f,errors='replace').read(); r=re.search(r'MPI_run_time\s*=\s*([\d.]+)',t)
    if 'BLOW' in t: print('0 BLOWUP'); sys.exit()
    if r: v=float(r[1])/j['steps']; break
if w!='debug': print(f'{v:.3f} {w}'); sys.exit()
T=[float(Dataset(f)['ocean_time'][-1])/86400 for f in sorted(glob.glob(A+'/out/*_rst.*.nc')) if re.search(r'\.0+\.nc$',f)]; h=int(24*60/v*j['dt']/3600//3*3)      # whole 3 h pieces that fit in 24 minutes
if h<3: print(f'{v:.3f} SLOW'); sys.exit()
print(f'{v:.3f} {max(T)+h/24+10/1440:.6f}')
P
)
case "$END" in BLOWUP) echo "STOP: $A blew up. Look with: python tools/find_blowup.py $WORK/runs/$A"; exit 1;; SLOW) echo "STOP: at $SPS s a step, 3 hours do not fit in the debug queue. Give a last day instead of debug."; exit 1;; esac
echo "$A -> $B, $SPS s a step"; SEC_PER_STEP=$SPS bash "$H/14_continue_600m.sh" "$END" "$A" "$B" > "$WORK/next200.txt" || { cat "$WORK/next200.txt"; exit 1; }
grep -v '^READY' "$WORK/next200.txt"; C="$WORK/runs/$B"; cd "$C"
if [ "$W" = debug ]; then sed -i -E 's/^#SBATCH -p .*/#SBATCH -p debug/; s/^#SBATCH -t .*/#SBATCH -t 00:30:00/' run.sl
else sed -i -E 's/^#SBATCH -p .*/#SBATCH -p compute/' run.sl; sed -i -E 's/(output_period_rst *= *)[0-9.*]+/\186400/' ocean_vars.opt; grep -q 'output_period_rst *= *86400' ocean_vars.opt || { echo "STOP: the restart interval could not be set"; exit 1; }
 rm -f roms; mkdir -p Compile; make > make.log 2>&1 || true; [ -x roms ] || { echo "STOP: it did not compile, see $C/make.log"; exit 1; }; fi
echo "READY. Submit with:  cd $C && sbatch run.sl"
