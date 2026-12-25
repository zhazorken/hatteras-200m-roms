#!/usr/bin/env python3
"""Where did a run blow up?   python find_blowup.py CASE [LOG]
Reads the log and the hourly surface files (*_rnd.*, one piece per processor); writes nothing. It prints the last Courant numbers and where they were,
then, for the last three good hours, the places that changed most in an hour compared with the hour before."""
import sys,glob,re,os,numpy as np
from netCDF4 import Dataset
C=sys.argv[1].rstrip('/'); L=sys.argv[2] if len(sys.argv)>2 else max(glob.glob(C+'/*.out'),key=os.path.getmtime)
g=Dataset(C+'/input/grd.nc'); lon,lat,h=[np.asarray(g[k][:],float) for k in('lon_rho','lat_rho','h')]; lon=np.where(lon>180,lon-360,lon); M,N=h.shape
def place(i,j): j,i=min(j,M-1),min(i,N-1); e=min(i,j,N-1-i,M-1-j); return f'i={i} j={j} ({lon[j,i]:.3f},{lat[j,i]:.3f}) depth {h[j,i]:.1f} m, {e} cells from the edge'
R=[]
for l in open(L,errors='replace'):
    p=l.split()
    if len(p)==9 and p[0].isdigit() and p[-1].isdigit() and 'NaN' not in l:
        try: R.append((int(p[0]),float(p[1]),float(p[4]),float(p[5]),int(p[6]),int(p[7]),int(p[8])))
        except ValueError: pass
print('LOG',L); print(' last lines: step, day, largest Courant number, its vertical part, place')
for r in R[-6:]: print(f'  {r[0]} {r[1]:.4f} {r[2]:.2f} {r[3]:.2f} level {r[6]} {place(r[4],r[5])}')
if R:
    q=np.array([r[2] for r in R]); k=q.argmax(); print(f' largest in the run: {q[k]:.2f} at day {R[k][1]:.3f}, {place(R[k][4],R[k][5])}'); from collections import Counter
    for (i,j),n in Counter((r[4]//10*10,r[5]//10*10) for r in R).most_common(4): print(f'  the maximum sat near {place(i+5,j+5)} in {100*n//len(R)}% of lines')
S=sorted({f.split('.')[-3] for f in glob.glob(C+'/out/*_rnd.*.nc') if re.search(r'\.\d{14}\.\d+\.nc$',f)})
P=sorted(glob.glob(f'{C}/out/*_rnd.{S[-1]}.*.nc')); P=[f for f in P if re.search(r'\.\d{14}\.\d+\.nc$',f)]; d=Dataset(P[0]); T=np.asarray(d['ocean_time'][:],float)/86400; nt=len(T); K=[k for k in('zeta','u_surf','v_surf','t_surf','s_surf') if k in d.variables]
rec=range(max(0,nt-4),nt); A={k:np.full((len(rec),M+1,N+1),np.nan) for k in K}
for f in P:
    d=Dataset(f); _,_,i0,j0=[int(x) for x in np.atleast_1d(d.partition)]
    for k in K: a=np.ma.filled(d[k][rec.start:nt].astype(float),np.nan); a[abs(a)>1e10]=np.nan; oj,oi=j0-1,i0-1; A[k][:a.shape[0],oj:oj+a.shape[1],oi:oi+a.shape[2]]=a
print('SURFACE, last hours: day '+', '.join(f'{T[r]:.4f}' for r in rec))
for k in K:
    a=A[k]; ok=[n for n in range(len(rec)) if np.isfinite(a[n]).any()]; x=[np.nanmax(abs(a[n])) if n in ok else np.nan for n in range(len(rec))]; print(f' {k}: largest size by hour '+' '.join(f'{q:.2f}' for q in x))
    if len(ok)>1:
        c=abs(a[ok[-1]]-a[ok[-2]]); b=abs(a[ok[-2]]-a[ok[-3]]) if len(ok)>2 else 0*c; e=np.nan_to_num(c-b); used=[]
        for q in np.argsort(e,axis=None)[::-1][:4000]:
            j,i=np.unravel_index(q,e.shape)
            if all(abs(i-u)+abs(j-v)>20 for u,v in used): used.append((i,j)); print(f'    changed {c[j,i]:.2f} (hour before {np.nan_to_num(b)[j,i]:.2f}), now {a[ok[-1]][j,i]:.2f}: {place(i,j)}')
            if len(used)==3: break
print('Not found this way: trouble that starts below the surface, or in the last minutes after the final hourly record.')
