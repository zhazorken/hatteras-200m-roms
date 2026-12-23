#!/bin/bash
# restart_test.sh NAME FEATURES : 2 h straight versus 1 h + restart + 1 h
n=$1; f=$2
./run_test.sh $n "$f" 120 --rst 3600 | grep "RAN\|FAIL"
cd c_$n; mkdir -p out2; r=$(ls out/*_rst.*010000.nc); cp $r input/rst.nc; (cd input; partit 1 2 rst.nc >/dev/null)
for rec in 2; do
sed -e "s#out/c_#out2/r${rec}_#" -e 's#input/ini.nc#input/rst.nc#' case.in > re$rec.in
python3 - re$rec.in $rec <<'P'
import sys,re; s=open(sys.argv[1]).read(); s=re.sub(r'(initial: NRREC  filename\n\s*)\d+',r'\g<1>'+sys.argv[2],s); s=re.sub(r'(NTIMES.*\n\s*)120',r'\g<1>60',s); open(sys.argv[1],'w').write(s)
P
mpirun -np 2 ./roms re$rec.in > re$rec.log 2>&1; grep -c DONE re$rec.log; grep -i "exact\|get_init" re$rec.log | head -4
cd out2; for b in $(ls r${rec}_*rst*.0.nc | sed 's/\.0\.nc$//'); do ncjoin $b.?.nc >/dev/null 2>&1; done; cd ..
python3 - $rec <<'P'
import sys,glob,re,numpy as np
from netCDF4 import Dataset
p=lambda d:[x for x in sorted(glob.glob(d)) if not re.search(r'\.\d\.nc$',x)][-1]
a=Dataset(p('out/*_rst.*')); b=Dataset(p(f'out2/r{sys.argv[1]}_*rst.*')); print('final times',a['ocean_time'][:]-b['ocean_time'][:],{v:float(abs(np.ma.filled(a[v][-1],0)-np.ma.filled(b[v][-1],0)).max()) for v in('zeta','ubar','u','v','temp','salt')})
P
done
