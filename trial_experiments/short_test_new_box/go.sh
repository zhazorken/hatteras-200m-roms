#!/bin/bash
# go.sh CASE INDIR N TILES DT NDTFAST STEPS NPROC FEATURES
source /home/claude/nest/env.sh; cd /home/claude/nest/short; T=/home/claude/hatteras-200m-roms/tools; set -e
python3 $T/make_case.py $1 --grid $2/grd.nc --N $3 --tiles $4 --dt $5 --ndtfast $6 --steps $7 --on ${8} --his ${9:-10800} --rst 86400 --ninfo ${10:-20} --build
rm -f $1/input/grd.nc; cp $2/*.nc $1/input/
python3 $T/prep/conserve_volume.py $2/grd.nc $1/input/bry.nc
python3 $T/prep/add_dyes.py --ini $1/input/ini.nc --bry $1/input/bry.nc --frc $1/input/frc.nc
python3 $T/check_case.py $1 --partition | tail -25
