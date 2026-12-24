#!/bin/bash
# Real depths, winds and the case for the 600 m results run, in one job.   sbatch -A cla342 scripts/prep_600m.sl
# Uses scripts/config.sh: copy config.results.sh there first. It can be submitted again: finished winds are kept.
#SBATCH -J prep600
#SBATCH -p shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 08:00:00
#SBATCH -o prep600.%j.out
set -eo pipefail; cd "$SLURM_SUBMIT_DIR"; source scripts/config.sh
stop(){ echo "STOP: $*"; exit 1; }
[ "$DAYS" = 43 ] && [ "$CASE200" = nc200 ] || stop "scripts/config.sh still has the test settings: cp scripts/config.results.sh scripts/config.sh"
[ -s "$SRTM15" ] || stop "no SRTM15 file at $SRTM15"
C="$WORK/runs/NC600"
if [ -n "$(ls "$C/out" 2>/dev/null)" ]; then
 python3 -c "import json,sys;c=json.load(open('$C/case.json'));sys.exit(c['steps']>5000)" 2>/dev/null || stop "$C holds output of a long run. Move it away yourself first."
 T="$WORK/runs/NC600_test"; [ ! -e "$T" ] || T="$T.$SLURM_JOB_ID"; mv "$C" "$T"; echo "the earlier test is now in $T"; fi
echo "== depths and grids"; bash scripts/02_make_grids.sh
echo "== winds, 600 m grid"; bash scripts/03_forcing.sh nc600 || stop "winds failed. If the error is about the network, run this on the login node, then submit this job again:  bash scripts/03_forcing.sh nc600"
echo "== 600 m case"; L="prep600.build.$SLURM_JOB_ID.log"; bash scripts/04_build_600m.sh > "$L" 2>&1 || true; cat "$L"; grep -q "^READY" "$L" || stop "the case is not ready: see the lines above"; rm -f "$L"
echo "PREP DONE"
