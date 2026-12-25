#!/usr/bin/env python3
"""Joins drifting-float output (CASE_part.*), which ncjoin cannot read, into one file per start time.
  python join_floats.py CASE_FOLDER
Writes CASE/out/NAME_floats.DATE.nc with lon, lat, z (m, for a sea surface at rest), x, y (rho points, first = 0), level (0 = bottom, N = surface),
u, v along the grid and w (m/s) as (time, float), missing where a float has left the grid."""
import sys,glob,re,collections,numpy as np
from netCDF4 import Dataset
from scipy.ndimage import map_coordinates
C=sys.argv[1].rstrip('/'); S=collections.defaultdict(list)
for f in glob.glob(C+'/out/*_part.*.nc'):
    m=re.match(r'(.*)_part\.(\d{14})\.\d+\.nc$',f)
    if m: S[m[1],m[2]].append(f)
if not S: raise SystemExit('no float files in '+C+'/out')
g=Dataset(C+'/input/grd.nc'); G=[np.asarray(g[k][:],float) for k in('lon_rho','lat_rho','h')]; ny,nx=G[0].shape; G[0]=(G[0]+180)%360-180
for (a,b),F in sorted(S.items()):
    R=[]; T=set()
    with Dataset(F[0]) as d: cw=np.asarray(d.Cs_w,float); hc=float(d.hc); big=float(d.big_number)
    for f in F:
        with Dataset(f) as d:
            t=np.asarray(d['ocean_time'][:]); T.update(t.tolist())
            if not len(d.dimensions['npart']): continue
            for r,x in enumerate(t):
                p=np.ma.filled(np.ma.masked_invalid(d['particles'][r]),0.); p=p[:,(p[0]>0)&(p[0]<big*len(F))&(p[0]==np.floor(p[0]))&(p[1]>-1)&(p[1]<nx)&(p[2]>-1)&(p[2]<ny)&(p[3]>=0)]; R.append((x,p))
    T=np.array(sorted(T)); tag=np.unique(np.concatenate([p[0] for _,p in R])); A=np.full((6,len(T),len(tag)),np.nan); n=0
    for x,p in R: i=np.searchsorted(T,x); j=np.searchsorted(tag,p[0]); n+=int(np.isfinite(A[0,i,j]).sum()); A[:,i,j]=p[1:7]
    o=Dataset(f'{a}_floats.{b}.nc','w'); o.createDimension('time',len(T)); o.createDimension('float',len(tag)); q=o.createVariable('ocean_time','f8',('time',)); q.units='seconds since 2000-01-01'; q[:]=T; o.createVariable('tag','f8',('float',))[:]=tag
    ok=np.isfinite(A[0]); lo,la,h=[np.where(ok,map_coordinates(k,[np.nan_to_num(A[1]),np.nan_to_num(A[0])],order=1,mode='nearest'),np.nan) for k in G]
    N=len(cw)-1; lev=np.minimum(A[2],N); s=(lev-N)/N; c=np.interp(np.nan_to_num(lev),np.arange(N+1),cw); z=h*(hc*s+h*c)/(hc+h)
    for k,v,u in (('lon',lo,'degrees_east'),('lat',la,'degrees_north'),('z',z,'m'),('x',A[0],'rho points'),('y',A[1],'rho points'),('level',lev,'levels'),('u',A[3],'m/s'),('v',A[4],'m/s'),('w',A[5],'m/s')):
        q=o.createVariable(k,'f4',('time','float'),zlib=True,fill_value=np.nan); q.units=u; q[:]=v
    o.close(); print(f'{a}_floats.{b}.nc: {len(tag)} floats, {len(T)} times, {np.isfinite(A[0]).sum(1).min()} to {np.isfinite(A[0]).sum(1).max()} at a time'+(f', {n} saved twice' if n else ''))
