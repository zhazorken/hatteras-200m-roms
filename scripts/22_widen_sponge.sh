#!/bin/bash
# Gives a case that is already built a wider damping band along its open edges and compiles it again. Inputs stay.   bash scripts/22_widen_sponge.sh [CASE=NC200S] [CELLS=60]
set -eo pipefail; source "$(dirname "$0")/env.sh"; C="$WORK/runs/${1:-NC200S}"; N=${2:-60}; [ -s "$C/case.in" ] || { echo "STOP: no case at $C"; exit 1; }
[ -z "$(ls "$C/out" 2>/dev/null)" ] || { echo "STOP: $C/out holds output of a run. Move that folder's files away first."; exit 1; }
[ "$(grep -c 'sponge_size = 15 ' "$ROMS_ROOT/src/set_nudgcof.F")" = 1 ] || { echo "STOP: set_nudgcof.F is not as expected"; exit 1; }
python "$HATTERAS_REPO/tools/sponge_file.py" "$C/input/grd.nc" "$ROMS_ROOT/src/set_nudgcof.F" "$N" "$C/set_nudgcof.F"; cp "$C/roms" "$C/roms.before"; rm -f "$C/roms"; cd "$C"; make > make.log 2>&1 || true
[ -x roms ] || { mv roms.before roms; echo "STOP: it did not compile, the old program is back. See $C/make.log"; exit 1; }
rm -f roms.before; echo "READY: damping band of $N cells in $C"
