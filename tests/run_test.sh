#!/bin/bash
# run_test.sh NAME FEATURES STEPS [extra make_case args]
# Set ROMS_ROOT, COMPILER, MPIHOME and NETCDFHOME, and run "python make_test_inputs.py inp", first.
cd "$(dirname "$0")"; n=$1; f=$2; s=$3; shift 3; rm -rf c_$n; mkdir c_$n
FR=input/frc.nc; [[ ,$f, == *,bulk,* ]] && FR=input/bulk.nc,input/frc.nc
python3 ../tools/make_case.py c_$n --grid inp/grd.nc --N 20 --tiles 1x2 --dt 60 --ndtfast 40 --steps $s --on "$f" --frc $FR --ntides ${NT:-1} --nriv 1 --his 3600 --rst 7200 --sponge 5 --budget 3600 --ninfo 1 --build "$@" || { tail -15 c_$n/make.log; exit 1; }
cd c_$n; cp ../inp/{ini,bry,frc,bulk,tide,river}.nc input/; for i in $RAW; do cp ../raw/$i.nc input/; done; rm input/grd.nc; cp ../inp/grd.nc input/; [ -f ../inp/edata.nc ] && cp ../inp/edata.nc input/
[[ ,$f, == *,dye,* ]] && python3 ../../tools/prep/add_dyes.py --ini input/ini.nc --bry input/bry.nc --frc input/frc.nc --river input/river.nc
cd input; for i in *.nc; do partit 1 2 $i >/dev/null 2>&1; done; cd ..
mpirun -np 2 ./roms case.in > log 2>&1; grep -q "MAIN: DONE\|main :: DONE\|DONE" log && echo "$n RAN" || { echo "$n FAILED"; tail -25 log; }
cd out; for b in $(ls *.0.nc 2>/dev/null | sed 's/\.0\.nc$//'); do ncjoin $b.?.nc >/dev/null 2>&1; done; ls
