#!/bin/bash
# Reruns the original 2 km East Coast model (August 2025 run) and also saves edge data for the 600 m grid every 30 minutes.
#   bash scripts/02c_rerun_2km_original.sh        builds $WORK/runs/EC2K. It submits nothing.
# Then:  cd $WORK/runs/EC2K && sbatch test.sl     2 model hours. When it ends:  python .../tools/check_2km.py . --test
#        sbatch run.sl                            the full run
# Your original folders are only read. Changes against the original case:
#   1. extract_data.opt: edge data on, single precision.  2. extract_data.F: saves T, S, u, v at the new time step, like zeta (it was one step late).
#   3. ocean_vars.opt: one full snapshot at START, for the 600 m start file.  4. No depth slices: the August 2025 run had none, and src/Makefile lacks them.
#      Also there: one list of names with unequal lengths, which not every compiler accepts, is written out,
#      and a flag that was never set to false for velocities (left to chance in memory) is set.
#      Records fall exactly on :00 and :30 (they were one time step late).
#   5. pre_step3d4S.F: drops an unused import that some compilers refuse.
# The April 2026 edits in src only act with GLS mixing or the nonhydrostatic option, which this case does not use.
set -e; source "$(dirname "$0")/env.sh"
SRC=${SRC_2KM:-/expanse/lustre/projects/cla342/kenzhao/roms-eastcoast}; PIECES=${PIECES_2KM:-$IN2KM/32x16}; R="$WORK/roms2km"; C="$WORK/runs/EC2K"; E="$WORK/grids/edata_2km_to_600m.nc"
die(){ echo "STOP: $*"; exit 1; }
for f in "$SRC/src/extract_data.F" "$SRC/Work/EastCoast2km/param.opt" "$E"; do [ -r "$f" ] || die "cannot read $f"; done
[ ! -e "$C/out" ] || [ -z "$(ls -A "$C/out")" ] || die "$C/out holds output. Move it away first."
read -r FROM NDAYS < <(python -c "import datetime as d,math;s=(d.date.fromisoformat('$START')-d.date(2018,4,22)).days;print(s,s+math.ceil(${KEEP_2KM:-max($DAYS,43)})+1)")   # long enough for the 43-day 600 m results run
[ "$FROM" -ge 1 ] || die "START=$START must be 23 April 2018 or later"
rm -rf "$R" "$C"; mkdir -p "$R/Tools-Roms" "$C/input" "$C/out"
cp -r "$SRC/src" "$R/src"; cp "$SRC"/Tools-Roms/{mpc,makedepf90} "$R/Tools-Roms/" 2>/dev/null || true; ln -s "$SRC/NHMG" "$R/NHMG"
for f in "$SRC"/Work/EastCoast2km/*.opt "$SRC/Work/EastCoast2km/random_output.F" "$SRC/Work/EastCoast2km/Makefile"; do cp "$f" "$C/"; done; rm -f "$C/zslice_output.opt" "$R/src"/zslice_output.*
[ -f "$R/NHMG/lib/libnhmg.a" ] || sed -i 's/^\(\s*LCDF *= *\)\$(NHMG_LIB)/\1/' "$R/src/Makedefs.inc"
# keep the list of dependencies that came with the source if its generator (makedepf90) does not run
sed -i 's/make depend 2>\/dev\/null || :/make depend 2>\/dev\/null; [ -s Make.depend ] || cp $(ROMS_ROOT)\/src\/Make.depend ./' "$C/Makefile"
sed -i 's/zslice_output\.o//g' "$R/src/Make.depend"
sed -i -E "s/(do_extract *= *)\.false\./\1.true./; s#extract_file *= *'[^']*'#extract_file = 'input/edata.nc'#; s/(edat_prec *= *)nf90_double/\1nf90_float /" "$C/extract_data.opt"
sed -i 's/nstp/nnew/g' "$R/src/extract_data.F"; sed -i "s/^\( *\)dname = (\/ 'np'\/\/label, 'time_'\/\/trim(obj(i)%set) \/)/\1dname(1) = 'np'\/\/label\n\1dname(2) = 'time_'\/\/trim(obj(i)%set)/; s/upe(1:nx,1:ny) = up *$/upe(1:nx,1:ny) = up(1:nx,1:ny)/; s/vpe(1:nx,1:ny) = vp *$/vpe(1:nx,1:ny) = vp(1:nx,1:ny)/" "$R/src/extract_data.F"
sed -i 's/if (n2==2) obj(iobj)%scalar = .true./obj(iobj)%scalar = (n2==2)/' "$R/src/extract_data.F"
sed -i '/call init_extract_data/{n;s/^ *return/        ! no return: records then fall on :00 and :30 exactly/}' "$R/src/extract_data.F"
sed -i 's/only: iTandS, t, itemp/only: iTandS, t/' "$R/src/pre_step3d4S.F"
sed -i -E "s/(wrt_file_his *= *)\.false\./\1.true./; s/(output_period_his *= *)[0-9*]+/\1$FROM*24*3600/" "$C/ocean_vars.opt"
grep -q 'do_extract = .true.' "$C/extract_data.opt" && [ "$(grep -c nnew "$R/src/extract_data.F")" = 6 ] && grep -q 'no return: records' "$R/src/extract_data.F" && grep -q 'scalar = (n2==2)' "$R/src/extract_data.F" && grep -q "dname(2) = 'time_'" "$R/src/extract_data.F" && grep -q "output_period_his = $FROM\*24" "$C/ocean_vars.opt" || die "the source is not the version this script was written for"
NX=$(sed -nE 's/.*NP_XI=([0-9]+), *NP_ETA=([0-9]+).*/\1 \2/p' "$C/param.opt"); NP=$((${NX% *}*${NX#* })); Z=$(printf "%0$(python -c "print(max(1,len(str($NP-1))))")d" 0)
# inputs: links to the pieces that were already split for these processors
one(){ local b; for b in "$@"; do [ -r "$PIECES/$b.$Z.nc" ] && { echo "$b"; return; }; done; die "none of these in $PIECES: $*" >&2; }
last=$(date -d "2018-04-22 +$NDAYS days" +%Y%m); BR="eastcoast_bry.20180422"; FR=; m=201804
while :; do FR="$FR eastcoast_frc.$m"; [ $m -gt 201804 ] && BR="$BR eastcoast_bry.${m}01"; [ $m -ge $last ] && break; m=$(date -d "${m}01 +1 month" +%Y%m); done
GR=$(one eastcoast_gridP eastcoast_grid); IN=$(one eastcoast_ini20180422 ini20180422); TI=$(one eastcoast_tidestpxo9 tidestpxo9); F="$TI"; for b in $FR $BR; do F="$F $(one $b)"; done
for b in $GR $IN $F; do n=$(ls "$PIECES" | grep -cE "^$b\.[0-9]{${#Z}}\.nc$" || true); [ "$n" = $NP ] || die "$b has $n pieces, expected $NP"; for f in "$PIECES/$b".*.nc; do ln -s "$f" "$C/input/"; done; done
cp "$E" "$C/input/edata.nc"
nml(){ cat <<X
title:
      East Coast 2 km, rerun with edge data for the 600 m grid

time_stepping: NTIMES   dt[sec]  NDTFAST  NINFO
               $1   ${DT_2KM:-180}   80   $2

S-coord: THETA_S,   THETA_B,    hc (m)
          6.0   6.0   250.0

grid:  filename
     input/$GR.nc

forcing: filename
$(for b in $F; do echo "     input/$b.nc"; done)

initial: NRREC  filename
          1
     input/$IN.nc

output_root_name:
     $3/eastcoast

lateral_visc:   VISC2,    VISC4    [m^2/sec for all]
                 0.       0.

rho0:
      1027.4

v_sponge:           V_SPONGE [m^2/sec]
                   200.0

tracer_diff2: TNU2(1:NT)           [m^2/sec for all]
 0. 0.

bottom_drag:     RDRG [m/s],  RDRG2,  Zob [m],  Cdb_min, Cdb_max
                  0.E-4       0.0E-3   0.02     1.E-4    1.E-2

gamma2:
                  1.D0

ubind: OBC binding velocity scale [m/s]
       0.2
X
}
STEPS=${STEPS_2KM:-$((NDAYS*480))}; mkdir -p "$C/out_test"; nml ${TEST_STEPS_2KM:-40} 1 out_test > "$C/test.in"; nml $STEPS 20 out > "$C/case.in"
for q in "test 00:30:00" "run 12:00:00"; do set -- $q; cat > "$C/$1.sl" <<X
#!/bin/bash
#SBATCH -J EC2K_$1
#SBATCH -p compute
#SBATCH -N $(( (NP+127)/128 ))
#SBATCH -n $NP
#SBATCH -t $2
#SBATCH --mem=0
#SBATCH --account=$ACCOUNT
#SBATCH -o %x.%j.out
cd \$SLURM_SUBMIT_DIR
source "$HATTERAS_REPO/scripts/env.sh"
ulimit -s unlimited
\${MPIRUN:-mpirun} -n $NP ./roms $([ $1 = test ] && echo test.in || echo case.in)
X
done
echo "building (log: $C/make.log)"; cd "$C"
PATH="$R/Tools-Roms:$PATH" ROMS_ROOT="$R" ${MAKE_2KM:-make} > make.log 2>&1 || true
[ -x roms ] || { grep -iE "error|undefined|not found" make.log | head -20; die "the build failed: see $C/make.log"; }
python "$HATTERAS_REPO/tools/check_2km.py" "$C" "$GRID_2KM" --days "$NDAYS"
echo "Next:  cd $C && sbatch test.sl"
