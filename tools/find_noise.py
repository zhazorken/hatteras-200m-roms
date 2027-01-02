#!/usr/bin/env python3
"""Where did ripples from cell to cell begin?   python find_noise.py RUN GRID.nc [HOURS]     Reads only the hourly surface files, the last HOURS (6) before the end.
For each hour: the places with the strongest ripple in the surface currents (current minus its 1-2-1 average in both directions, largest mean over 9 x 9 cells of a piece)."""
import sys,re,glob,numpy as np
from netCDF4 import Dataset
from scipy.ndimage import uniform_filter
g=Dataset(sys.argv[2]); lo=(np.asarray(g['lon_rho'][:],float)+180)%360-180; la=np.asarray(g['lat_rho'][:]); h=np.asarray(g['h'][:]); m=np.asarray(g['mask_rho'][:])>0; R={}; n=int(sys.argv[3]) if len(sys.argv)>3 else 6
F=sorted(glob.glob(sys.argv[1]+'/out/*_rnd.*.nc')); S=sorted({f.split('.')[-3] for f in F})[-2:]
def rip(a): b=.25*a[2:]+.5*a[1:-1]+.25*a[:-2]; c=.25*b[:,2:]+.5*b[:,1:-1]+.25*b[:,:-2]; return np.abs(a[1:-1,1:-1]-c)
for f in F:
    if f.split('.')[-3] not in S: continue
    with Dataset(f) as d:
        q=[int(x) for x in np.atleast_1d(d.partition)]; J,I=q[3]-1,q[2]-1; t=np.asarray(d['ocean_time'][:])/86400; M,L=d['t_surf'].shape[1:]; w=m[J:J+M,I:I+L]
        for k in range(len(t)):
            u,v=np.ma.filled(d['u_surf'][k],0.)[:M,:L],np.ma.filled(d['v_surf'][k],0.)[:M,:L]; a,b=min(u.shape[0],v.shape[0]),min(u.shape[1],v.shape[1]); x=rip(u[:a,:b])+rip(v[:a,:b]); x[~np.isfinite(x)]=9; ok=uniform_filter(w[:a,:b].astype(float),5)[1:-1,1:-1]>.99; y=uniform_filter(np.where(ok,np.minimum(x,9),0),9); j,i=np.unravel_index(y.argmax(),y.shape); R.setdefault(round(t[k],3),[]).append((float(y.max()),J+j+1,I+i+1,f.split('.')[-2]))
for t in sorted(R)[-n:]:
    a=sorted(R[t])[::-1]; print(f'day {t:.3f}: middle piece {a[len(a)//2][0]:.4f} m/s. Strongest:'); [print(f'    {x:.4f} m/s  {la[j,i]:.2f}N {-lo[j,i]:.2f}W depth {h[j,i]:5.0f} m  j {j} i {i} piece {p}') for x,j,i,p in a[:4]]
