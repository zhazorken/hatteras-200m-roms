#!/usr/bin/env python3
"""Puts the section output of tools/make_sections.py together.   python join_sections.py CASE [iso100 crs03 ...]
Writes CASE/out/sections_NAME.nc: temp, salt, u, v (time, s_rho, point), zeta, ubar, vbar (time, point), with lon, lat, h, angle and distance (km).
iso sections: v = flow onto the shelf, u = along it. crs sections: u = offshore, v = along the shelf."""
import sys,glob,numpy as np
from collections import defaultdict
from netCDF4 import Dataset
C=sys.argv[1].rstrip('/'); mt=Dataset(C+'/input/sections.nc'); names=sys.argv[2:] or list(mt.dimensions); F=sorted(glob.glob(C+'/out/*_ext.*.*.nc')); P=defaultdict(list); T=defaultdict(set)
for f in F:
    with Dataset(f) as d:
        for k,v in d.variables.items():
            q=k.split('_')
            if q[0] in names and len(q)==3: t=np.asarray(d[q[0]+'_time'][:]); P[q[0],q[1]].append((f,k,int(q[2]),int(v.start)-1,v.shape[-1],t)); T[q[0]].update(t.tolist())
if not P: raise SystemExit('no section data in '+C+'/out')
bad=0
for s in names:
    t=np.array(sorted(T[s])); n=len(mt.dimensions[s]); seg=np.asarray(mt[s+'_segment'][:]).astype(int); o=Dataset(f'{C}/out/sections_{s}.nc','w'); o.createDimension('time',len(t)); o.createDimension('point',n); q=o.createVariable('ocean_time','f8',('time',)); q.units='seconds since 2000-01-01'; q[:]=t
    for k in('lon','lat','h','angle','km'): o.createVariable(k,'f8',('point',))[:]=mt[f'{s}_{k}'][:]
    for (a,k) in sorted(P):
        if a!=s: continue
        x=None
        for f,vn,g,st,cnt,tt in P[a,k]:
            with Dataset(f) as d:
                y=np.ma.filled(np.ma.masked_invalid(d[vn][:]),np.nan)
                if x is None: x=np.full((len(t),)+y.shape[1:-1]+(n,),np.nan,'f4')
                x[np.ix_(np.searchsorted(t,tt),*[np.arange(q) for q in y.shape[1:-1]],np.flatnonzero(seg==g)[st:st+cnt])]=y
        dm=('time','s_rho','point') if x.ndim==3 else ('time','point')
        if x.ndim==3 and 's_rho' not in o.dimensions: o.createDimension('s_rho',x.shape[1])
        o.createVariable(k,'f4',dm,zlib=True,complevel=1)[:]=x; miss=int(np.isnan(x).reshape(-1,n).any(0)[seg>0].sum()); bad+=miss
        if miss: print(f'  {s} {k}: {miss} points with gaps')
    o.close(); print(f'sections_{s}.nc: {len(t)} times, {n} points')
sys.exit(bad>0)
