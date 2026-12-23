#!/usr/bin/env python3
"""Join extract_data pieces into a UCLA-ROMS boundary file (time in days). Replaces extract_data_join, which crashes with gfortran.
python join_boundary.py SETNAME OUT.nc root_ext.*.nc   (e.g. SETNAME = grid200)"""
import sys,numpy as np
from collections import defaultdict
from netCDF4 import Dataset
st,out=sys.argv[1:3]; by=defaultdict(dict); T=defaultdict(dict)
for f in sorted(sys.argv[3:]):
    d=Dataset(f)
    if st+'_time' not in d.variables: continue
    t=np.array(d[st+'_time'][:])
    for n,v in d.variables.items():
        if n.startswith(st+'_') and n!=st+'_time':
            k=n[len(st)+1:]; a=np.array(v[:])
            for r,x in enumerate(t): by[k].setdefault(x,np.full(a.shape[1:-1]+(int(v.dsize),),np.nan))[...,int(v.start)-1:int(v.start)-1+a.shape[-1]]=a[r]
A={k:float(getattr(d,k)) for k in('theta_s','theta_b','hc') if hasattr(d,k)}
times=sorted(next(iter(by.values()))); o=Dataset(out,'w',format='NETCDF3_64BIT_OFFSET'); o.createDimension('bry_time',len(times)); q=o.createVariable('bry_time','f8',('bry_time',)); q.units='days'; q[:]=np.array(times)/86400
for k,V in by.items():
    assert sorted(V)==times,k; a=np.array([V[t] for t in times]); b=k.split('_')[-1]; w=b in('west','east'); h={'u':'eta_rho' if w else 'xi_u','v':'eta_v' if w else 'xi_rho'}.get(k[0],'eta_rho' if w else 'xi_rho')
    # Child points where the parent is all land arrive as NaN. Tracers and zeta: copy the nearest valid point along the side. Velocities: 0.
    bad=np.isnan(a).all(axis=tuple(range(a.ndim-1))); gap=int(bad.sum())
    if gap and k.split('_')[0] not in('u','v','ubar','vbar','up','vp') and not bad.all():
        ok=np.flatnonzero(~bad); a=a[...,ok[np.abs(np.arange(a.shape[-1])[:,None]-ok).argmin(1)]]
    left=int(np.isnan(a).sum()); a=np.nan_to_num(a)
    for n,s in ((h,a.shape[-1]),)+((('s_rho',a.shape[1]),) if a.ndim==3 else ()):
        if n not in o.dimensions: o.createDimension(n,s)
    o.createVariable(k,'f8',('bry_time',)+(('s_rho',) if a.ndim==3 else ())+(h,))[:]=a
    if gap: print('  %s: %d points on parent land, %s'%(k,gap,'filled from the nearest wet point' if left==0 else 'set to 0'))
o.setncatts(A)   # levels of the PARENT: see edge_levels.py
print(out,len(times),'records, every %.0f min,'%(np.diff(times).mean()/60 if len(times)>1 else 0),len(by),'variables'); o.close()
