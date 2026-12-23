#!/bin/bash
# resumable: finished runs are skipped
cd "$(dirname "$0")"   # set ROMS_ROOT, COMPILER and PATH first; record of the trial, edit paths to reuse
for n in base twin r800 nowind wind4 windrev cooling tides smooth; do
 c=r_$n; [ -f $c/finished ] && continue; rm -rf $c
 F=dye,avg,surface,zslice; [ $n = tides ] && F=$F,tides; DT=60; S=4320; [ $n = r800 ] && DT=120 S=2160
 python3 ../tools/make_case.py $c --grid v_$n/grd.nc --N 32 --tiles 1x2 --dt $DT --ndtfast 44 --steps $S --on $F --ntides 1 --his 21600 --rst 86400 --ninfo 60 --build || continue
 rm $c/input/grd.nc; cp v_$n/*.nc $c/input/; (cd $c/input; for i in *.nc; do partit 1 2 $i >/dev/null; done)
 python3 ../tools/check_case.py $c | grep "PROBLEM\|READY"
 (cd $c; mpirun -np 2 ./roms case.in > log 2>&1; grep -q DONE log && (cd out; for b in $(ls *.0.nc | sed 's/\.0\.nc$//'); do ncjoin $b.?.nc >/dev/null 2>&1 && rm $b.?.nc; done) && touch finished); [ -f $c/finished ] && echo "$n finished $(grep MPI_run $c/log)" || echo "$n FAILED"
done; echo ALL
