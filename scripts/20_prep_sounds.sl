#!/bin/bash
# DEMONSTRATION: a short 200 m run with Pamlico, Croatan, the eastern end of Albemarle and the inlets open.   sbatch -A cla342 scripts/20_prep_sounds.sl [START] [DAYS]
# Needs $WORK/crm_nc.nc (docs/RUNBOOK.md) and the 600 m run. Builds the grid, the winds and the case runs/NC200S. Can be submitted again: finished winds, start and edge files are kept, so a job that ran out of time goes on from there.
#SBATCH -J prepS
#SBATCH -p shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 04:00:00
#SBATCH -o prepS.%j.out
set -eo pipefail; cd "${SLURM_SUBMIT_DIR:-.}"; source scripts/env.sh; source scripts/lib.sh; stop(){ echo "STOP: $*"; exit 1; }
START=${1:-2018-05-20}; DAYS=${2:-6}; SPINUP_DAYS=0; SECTIONS=; DYE_DEPTH=; RIVERS=yes; TIDE_200=; EXTRA_CASE="--his 86400 --rst 10800 --sponge-cells 60"; RIVER_ARGS="--csv $HATTERAS_REPO/tools/rivers_sounds.csv --inside 1"; INI_HOOK="$HATTERAS_REPO/tools/prep/sounds_start.py"; export SOUNDS_OBS="$WORK/sounds_salinity.csv"; [ -s "$SOUNDS_OBS" ] || echo "NOTE: no $SOUNDS_OBS, so the sounds start from the idealized salinity (scripts/23_get_salinity.sh)"; export OMP_NUM_THREADS=4 MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_$USER"
R="$WORK/runs/NC600_b/out"; G="$WORK/grids"; C="$WORK/runs/NC200S"; [ -s "$WORK/crm_nc.nc" ] || stop "no $WORK/crm_nc.nc"; [ -z "$(ls "$C/out" 2>/dev/null)" ] || stop "$C/out holds output. Move it away first."
echo "== grid"; python tools/prep/open_sounds.py "$G/nc200_grd.nc" "$WORK/crm_nc.nc" "$G/nc200s_grd.nc" --png "$WORK/sounds_map.png"
echo "== 600 m snapshot for the start"
read -r SET START_DAY < <(python - "$R" "$START" <<'P'
import sys,glob,re,datetime as d; from netCDF4 import Dataset
t=(d.date.fromisoformat(sys.argv[2])-d.date(2000,1,1)).days
for f in sorted(glob.glob(sys.argv[1]+'/*_his.*.nc')):
    r=re.search(r'/([^/]*\.\d{14})\.0+\.nc$',f)
    if r:
        for x in Dataset(f)['ocean_time'][:]/86400:
            if abs(x-t)<.01: print(r[1],repr(float(x))); sys.exit()
P
) || true
[ -n "${START_DAY:-}" ] || stop "the 600 m run has no snapshot at 00:00 on $START"; echo "$SET, day $START_DAY"; join_out "$R" "$SET.*.nc" || stop "the snapshot could not be joined"
echo "== winds"; W0="$(date -d "$START -1 day" +%F)T18"; W1="$(date -d "$START +$DAYS days" +%F)T06"; B="$WORK/forcing/nc200s_bulk_${START}_${DAYS}d.nc"
[ -s "$B" ] || { rm -f "$B.part"; python tools/prep/conus404.py "$G/nc200s_grd.nc" "$B.part" "$W0" "$W1" ${WIND_SRC:+--src "$WIND_SRC"}; mv "$B.part" "$B"; }
KEEP="$WORK/forcing/try_${START}_${DAYS}d_$(cat "$SOUNDS_OBS" 2>/dev/null | md5sum | cut -c1-8)"; echo "== case, $(date +%T)"; L="$(pwd)/prepS.build.$SLURM_JOB_ID.log"; set +e; (set -e; build_nest NC200S "$G/nc600_grd.nc" "$G/nc200s_grd.nc" "$R/$SET.nc" "$(echo $R/*_ext.*.nc)" grid200 "$B" "" "" 40 16x16 25 50 surface) > "$L" 2>&1; RC=$?; set -e; cat "$L"; [ $RC = 0 ] && grep -q "^READY" "$L" || stop "the case is not ready: see the lines above"; rm -f "$L"; rm -rf "$KEEP"
# first a test of 6 h 15 min in the debug queue: restart files every 3 h
cp "$C/case.in" "$C/case.full.in"; cp "$C/run.sl" "$C/run.full.sl"; python - "$C" <<'P'
import sys,re,json; C=sys.argv[1]; t=open(C+'/case.in').read(); t,k=re.subn(r'(NTIMES[^\n]*\n\s*)\d+',r'\g<1>900',t); assert k==1; open(C+'/case.in','w').write(t); r=open(C+'/run.sl').read(); r=re.sub(r'(?m)^#SBATCH -p .*','#SBATCH -p debug',r); r=re.sub(r'(?m)^#SBATCH -t .*','#SBATCH -t 00:30:00',r); open(C+'/run.sl','w').write(r); c=json.load(open(C+'/case.json')); c['steps']=900; json.dump(c,open(C+'/case.json','w'),indent=1)
P
echo "PREP DONE. Test, 2 nodes, at most 30 minutes:  cd $C && sbatch run.sl   Then: bash scripts/24_next_200m.sh debug"
