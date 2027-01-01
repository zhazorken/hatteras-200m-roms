#!/usr/bin/env python3
"""Start values inside the sounds, which the 600 m run does not have.   python sounds_start.py GRID.nc INI.nc   (GRID from open_sounds.py; INI is changed)
At rest, level with the sea outside the inlets, mixed from top to bottom, temperature of the nearest sea water. Salinity is an IDEALIZED pattern: close to
the sea at the inlets, about 18 in the middle of Pamlico, 3 in Albemarle and 6 toward the rivers. A run of days cannot change it much.
With SOUNDS_OBS=file.csv (get_salinity.py) that pattern is corrected toward the observations: station means over depth and time, the nearer to the start the
heavier (10 days), spread over about 25 km. Far from any station, as in eastern Pamlico, the idealized pattern stays."""
import sys,numpy as np
from netCDF4 import Dataset; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from open_sounds import INLETS
g=Dataset(sys.argv[1]); S=np.asarray(g['mask_sounds'][:])>0; m=np.asarray(g['mask_rho'][:])>0; lo=(np.asarray(g['lon_rho'][:],float)+180)%360-180; la=np.asarray(g['lat_rho'][:],float)
if not S.any(): raise SystemExit('STOP: no sounds in '+sys.argv[1])
km=np.min([np.hypot((lo-a)*np.cos(np.radians(b)),la-b)*111.2 for n,(a,b) in INLETS.items() if n!='Beaufort'],0); far=18-15*np.clip((la-35.7)/.35,0,1); far=np.minimum(far,18-12*np.clip((-76.3-lo)/.45,0,1)); W=np.exp(-np.maximum(km-2,0)/12); adj=np.zeros(lo.shape)
def observed(f,t0,base):
    import csv,datetime as dt
    Q={}
    for r_ in csv.DictReader(open(f)):
        d=(dt.date.fromisoformat(r_['date'][:10])-dt.date(2000,1,1)).days+.5; w=np.exp(-.5*((d-t0)/10)**2); q=Q.setdefault((round(float(r_['lon']),3),round(float(r_['lat']),3)),[0,0,r_['station'],0]); q[0]+=w*float(r_['salinity']); q[1]+=w; q[3]+=1
    J,I=np.where(S); use=[]
    for (x,y),(a,w,n,c) in Q.items():
        if w<.05: continue
        d=np.hypot((lo[J,I]-x)*np.cos(np.radians(35.4)),la[J,I]-y)*111.2; k=d.argmin()
        if d[k]<5: use.append((lo[J[k],I[k]],la[J[k],I[k]],a/w,base[J[k],I[k]],n,c))
    if not use: print('NOTE: no station lies in the sounds of the grid'); return
    X=np.array([u[:4] for u in use]); D=lambda a,b,c,d:np.hypot((a-c)*.815,b-d)*111.2; C=lambda d:np.exp(-.5*(d/25)**2); K=C(D(X[:,0][:,None],X[:,1][:,None],X[:,0],X[:,1]))+np.eye(len(X))*.1; z=np.linalg.solve(K,X[:,2]-X[:,3])
    for a,b in zip(X,z): adj[J,I]+=b*C(D(lo[J,I],la[J,I],a[0],a[1]))
    print(f'{len(use)} stations in the sounds. station, observed, idealized, used:')
    for u in use: k=np.hypot(lo-u[0],la-u[1]).argmin(); print(f'  {u[4][:34]:34s} {u[0]:8.3f} {u[1]:7.3f}  {u[2]:5.1f} {u[3]:5.1f} {np.clip(base.flat[k]+adj.flat[k],.1,36):5.1f}  ({u[5]} values)')
with Dataset(sys.argv[2],'a') as d:
    zt=np.asarray(d['zeta'][0]); near=m&~S&(km<8); z0=zt[near].mean(); print(f'sea level outside the inlets {z0:+.2f} m, set in the sounds'); zt[S]=z0; d['zeta'][0]=zt; U=S[:,1:]|S[:,:-1]; V=S[1:]|S[:-1]
    for n,K in(('ubar',U),('vbar',V)): x=np.asarray(d[n][0]); x[K]=0; d[n][0]=x
    sf=np.asarray(d['salt'][0,-1]); obs=os.environ.get('SOUNDS_OBS','')
    if obs and os.path.exists(obs): observed(obs,float(d['ocean_time'][0])/86400,far+(np.maximum(sf,far)-far)*W)
    for k in range(len(d.dimensions['s_rho'])):
        for n,K in(('u',U),('v',V)): x=np.asarray(d[n][0,k]); x[K]=0; d[n][0,k]=x
        s=np.asarray(d['salt'][0,k]); s[S]=np.clip(far+(np.maximum(s,far)-far)*W+adj,.1,np.maximum(s,1.))[S]; d['salt'][0,k]=s
        if k==0: print(f'salinity in the sounds {s[S].min():.1f} to {s[S].max():.1f}, mean {s[S].mean():.1f}')
