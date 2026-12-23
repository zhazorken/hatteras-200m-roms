import glob,re,numpy as np; from netCDF4 import Dataset
F=lambda c,k:[Dataset(x) for x in sorted(glob.glob(f'c_{c}/out/c_{c}_{k}.*')) if not re.search(r'\.\d\.nc$',x)]
for c in('h2','h10','wrf'):
    s=F(c,'flx_his')[0]; q=s['shflx'][:,40,50]*1027.4*3985; e=s['ssflx'][:,40,50]/35*86400*1000; t=F(c,'his')[-1]['temp'][-1,-1,40,50]; print(c,'night heat flux %.1f W/m2; mean %.1f; evaporation minus rain %.2f mm/day; stress %.4f; SST at end %.3f'%(q[2],q.mean(),e.mean(),s['svstr'][5,40,50]*1027.4,t))
