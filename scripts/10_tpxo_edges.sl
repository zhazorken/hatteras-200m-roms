#!/bin/bash
# Replaces the edge tide of runs/EC2K_G: TPXO in place of the tide of the 6 km run, which is too weak.   sbatch -A cla342 scripts/10_tpxo_edges.sl
# Reads the tide file the case already uses for its tidal potential, checks it against two gauges, and rewrites only glorys_bry2d.
#SBATCH -J tpxoEC2KG
#SBATCH -p debug
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 00:30:00
#SBATCH -o tpxoEC2KG.%j.out
set -e; cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"; source scripts/env.sh; set -o pipefail
die(){ echo "STOP: $*"; exit 1; }
X="$WORK/runs/EC2K_G"; O="$WORK/glorys"; B=2018-04-22; END=${END_2KM:-2018-06-24}; I="$X/input"; N="$X/tpxo_new"
[ -s "$X/setup.txt" ] && [ -s "$I/glorys_bry2d.nc" ] || die "$X is not built (script 09)"; [ -z "$(ls -A "$X/out" 2>/dev/null)" ] || die "$X/out holds output. Move it away first."
[ -z "$(squeue -h -u "$USER" -n EC2K_test,EC2K_run 2>/dev/null)" ] || die "a 2 km job is queued or running. Cancel it first (scancel), since it reads these files."
mkdir -p "$N"
python "$HATTERAS_REPO/tools/prep/glorys_to_2km.py" "$GRID_2KM" "$N" "$B" "$END" --glorys "$O/glorys_2018*.nc" --tide-file "$I/eastcoast_tidestpxo9.*.nc" --old "$I/glorys_bry2d.nc" --levels "$(cat "$X/setup.txt")" --only bry2d $TPXO_OPTIONS
read -r nx ny < <(sed -nE 's/.*NP_XI=([0-9]+), *NP_ETA=([0-9]+).*/\1 \2/p' "$X/param.opt")
cd "$N"; partit "$nx" "$ny" glorys_bry2d.nc > partit.log 2>&1 || true; n=$(ls | grep -cE '^glorys_bry2d\.[0-9]+\.nc$' || true); [ "$n" = $((nx*ny)) ] || die "$n pieces, expected $((nx*ny)): $N/partit.log"
mkdir -p "$X/tide_6km"; [ -e "$X/tide_6km/glorys_bry2d.nc" ] || mv "$I/glorys_bry2d.nc" "$X/tide_6km/"; mv -f "$N"/glorys_bry2d*.nc "$I/"; echo "glorys_bry2d: $n pieces replaced. The old joined file is in $X/tide_6km"
python "$HATTERAS_REPO/tools/check_2km.py" "$X" "$GRID_2KM" --days $(( ($(date -d "$END" +%s)-$(date -d "$B" +%s)+7200)/86400 ))
echo "Next:  cd $X && sbatch test.sl       then, when it has ended well:  sbatch run.sl"
