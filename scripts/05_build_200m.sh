#!/bin/bash
# 200 m nest inside the finished 600 m run. The start file is the 600 m snapshot at START_DAY.
source "$(dirname "$0")/env.sh"; source "$HATTERAS_REPO/scripts/lib.sh"; G="$WORK/grids"; R="$WORK/runs/NC600/out"; SPIN=${SPINUP_DAYS:-1}
case $CASE200 in mid200) N=60; NF=44; S_=mid200;; nc200) N=100; NF=50; S_=grid200;; *) echo "CASE200 must be mid200 or nc200"; exit 1;; esac
[ "$CASE200" = nc200 ] && [ "$TILES_200" = 16x8 ] && { echo "TILES_200=16x8 is for mid200. For nc200 set TILES_200=56x32 in scripts/config.sh"; exit 1; }
python -c "import sys;sys.exit(0 if $DAYS>$SPIN+0.05 else 1)" || { echo "DAYS=$DAYS leaves nothing after SPINUP_DAYS=$SPIN: raise DAYS or lower SPINUP_DAYS"; exit 1; }
BULK=$(bulk_file "$CASE200")
join_out "$R" '*_his.??????????????.*.nc' || exit 1
# edge data begin 30 minutes after the 600 m start, so the 200 m run starts from the first 600 m snapshot after that
S=$(python -c "import datetime as d;print((d.date.fromisoformat('$START')-d.date(2000,1,1)).days)"); START_DAY=${START_DAY:-$(python -c "print($S+$SPIN)")}; DAYS=$(python -c "print($DAYS-$SPIN-0.05)")
J=$(ls "$R"/*_his.??????????????.nc | tr '\n' ' ')
build_nest "$(echo $CASE200 | tr a-z A-Z)" "$G/nc600_grd.nc" "$G/${CASE200}_grd.nc" "$J" "$(echo $R/*_ext.*.nc)" $S_ "$BULK" "$TIDE_200" "" $N "$TILES_200" 25 $NF "$FEATURES_200"
