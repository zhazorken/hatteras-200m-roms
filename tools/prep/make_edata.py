#!/usr/bin/env python3
"""Tell a parent run where to save boundary data for a child nest.
  python make_edata.py PARENT_GRD.nc CHILD_GRD.nc edata.nc [--set grid200] [--period 1800] [--pflux] [--dyes]
--pflux also saves the internal-tide pressure flux (parent needs feature pflux). --dyes also saves all extra tracers (gsdye, shelfdye)."""
import argparse,numpy as np
from netCDF4 import Dataset
from scipy.interpolate import LinearNDInterpolator
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
a('parent'); a('child'); a('out'); a('--set',default='grid200'); a('--period',type=float,default=1800.); a('--pflux',action='store_true'); a('--dyes',action='store_true'); o=p.parse_args()
P,C=Dataset(o.parent),Dataset(o.child); w=lambda x:(np.asarray(x[:],float)+180)%360-180; PL,PA=w(P['lon_rho']),np.asarray(P['lat_rho'][:],float); k=np.cos(np.radians(PA.mean())); CL,CA=w(C['lon_rho']),np.asarray(C['lat_rho'][:],float); m=np.asarray(C['mask_rho'][:]); an=np.asarray(C['angle'][:],float); pm_=np.asarray(P['mask_rho'][:])
if abs(an).max()>6.5: raise SystemExit('child angle looks like degrees; radians expected')
J,I=np.mgrid[:PL.shape[0],:PL.shape[1]]; f=LinearNDInterpolator(np.c_[PL.ravel()*k,PA.ravel()],np.c_[J.ravel(),I.ravel()].astype(float)); av=lambda q,x:.5*(np.take(q,range(1,q.shape[x]),x)+np.take(q,range(q.shape[x]-1),x))
G=dict(r=(CL,CA,an,m),u=(av(CL,1),av(CA,1),av(an,1),m[:,1:]*m[:,:-1]),v=(av(CL,0),av(CA,0),av(an,0),m[1:]*m[:-1])); d=Dataset(o.out,'w'); d.createDimension('two',2); d.createDimension('three',3)
V=dict(r='zeta, temp, salt'+(', bgc' if o.dyes else ''),u='ubar, u'+(', up' if o.pflux else ''),v='vbar, v'+(', vp' if o.pflux else ''))
for side,s in dict(west=np.s_[:,0],east=np.s_[:,-1],south=np.s_[0,:],north=np.s_[-1,:]).items():
    if G['r'][3][s].sum()==0: print(side,'is all land: closed, nothing saved'); continue
    for t,(lo,la,ang,mk) in G.items():
        j,i=f(np.c_[lo[s]*k,la[s]]).T; wet=mk[s]>0
        if not np.isfinite(i[wet]).all(): raise SystemExit(f'child {side} side leaves the parent grid')
        if side!='' and wet.any() and (min(i[wet].min(),j[wet].min())<2 or i[wet].max()>PL.shape[1]-3 or j[wet].max()>PL.shape[0]-3): raise SystemExit(f'child {side} side is within 2 cells of the parent edge')
        dry=wet&(pm_[np.clip(np.round(np.nan_to_num(j)).astype(int),0,pm_.shape[0]-1),np.clip(np.round(np.nan_to_num(i)).astype(int),0,pm_.shape[1]-1)]==0)
        if t=='r' and dry.any(): print(f'note: {dry.sum()} wet child points on the {side} side sit on parent land; join_boundary.py fills them from their nearest wet neighbor')
        i=np.where(np.isfinite(i),i-.5,-1e5); j=np.where(np.isfinite(j),j-.5,-1e5); dn=o.set+('_eta_' if side in('west','east') else '_xi_')+('v' if t=='v' and side in('west','east') else 'u' if t=='u' and side in('south','north') else 'rho')
        if dn not in d.dimensions: d.createDimension(dn,i.size)
        q=d.createVariable(f'{o.set}_{side}_{t}','f4',('two' if t=='r' else 'three',dn)); q[:]=np.array([i,j] if t=='r' else [i,j,ang[s]]); q.output_vars=V[t]; q.output_period=o.period
d.close(); print('wrote',o.out)
