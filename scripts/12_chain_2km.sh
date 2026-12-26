#!/bin/bash
# Sends the short test, the long 2 km run (which starts only if the test passes) and the Gulf Stream check, one after the other.
#   bash scripts/12_chain_2km.sh [CASE]          default EC2K_GR, on a login node. Needs about 2,900 core-hours left: 2,100 used, the rest held while it runs.
set -e; source "$(dirname "$0")/env.sh"; N=${1:-EC2K_GR}; X="$WORK/runs/$N"; cd "$X" || exit 1
[ -x roms ] && [ -f test.sl ] && [ -f run.sl ] || { echo "STOP: $X is not built"; exit 1; }
[ -z "$(ls -A out 2>/dev/null)" ] || { echo "STOP: $X/out holds output. Move it away first."; exit 1; }
[ -z "$(squeue -h -u "$USER" -n EC2K_test,EC2K_run -o %i 2>/dev/null)" ] || { echo "STOP: another 2 km job is queued or running. Cancel it first (scancel):"; squeue -u "$USER"; exit 1; }
cat > gate.txt <<'G'
[ -f "EC2K_test.$TESTID.out" ] && python "$HATTERAS_REPO/tools/check_2km.py" . --test || { echo "GATE: the short test did not pass, so the long run was not started"; exit 1; }
G
sed '/env\.sh/r gate.txt' run.sl > night.sl; grep -q GATE night.sl || { echo "STOP: could not add the check to run.sl"; exit 1; }
cat > after.sl <<G
#!/bin/bash
#SBATCH -J gsCheck
#SBATCH -p shared
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o gsCheck.%j.out
cd "$X"; source "$HATTERAS_REPO/scripts/env.sh"
grep -E "BLOW|ERROR|DONE|GATE" EC2K_run.*.out
python "\$HATTERAS_REPO/tools/check_2km.py" . --done
python "\$HATTERAS_REPO/tools/gulf_stream_position.py" "\$GRID_2KM" "new=$X/out/*_rnd.*.nc" "altimetry=\$WORK/glorys/altimetry.nc" "GLORYS=\$WORK/glorys/glorys_2018*.nc" --days 2018-05-01 ${END_2KM:-2018-06-24} --every 12 --png gs_new.png
G
T=$(sbatch --parsable test.sl); T=${T%%;*}; J=$(sbatch --parsable --dependency=afterany:$T --export=ALL,TESTID=$T night.sl); J=${J%%;*}; K=$(sbatch --parsable -A "$ACCOUNT" --dependency=afterany:$J after.sl)
echo "$N: test $T, long run $J, Gulf Stream check ${K%%;*}"; squeue -u "$USER" || true
