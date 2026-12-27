#!/usr/bin/env python3
"""Move edge data from the parent's vertical levels to the nest's, by depth.
  python edge_levels.py CHILD_GRD.nc BRY_IN.nc BRY_OUT.nc N theta_s theta_b hc [--parent 6,6,250]
ROMS saves edge data on the parent's levels. Parent settings are read from BRY_IN (join_boundary.py stores them) or given
with --parent. Depths near the edge must match the parent's, as make_grids.py ensures. After the move, u and v are
shifted by a constant so that their depth mean equals ubar and vbar."""
import time,argparse,numpy as np
from netCDF4 import Dataset
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
a('grid'); a('src'); a('out'); a('N',type=int); a('ts',type=float); a('tb',type=float); a('hc',type=float); a('--parent',default=''); o=p.parse_args()
def z(h,ze,N,ts,tb,hc,w=False):
    s=(np.arange(N+1)-N)/N if w else (np.arange(1,N+1)-N-.5)/N; c=(1-np.cosh(ts*s))/(np.cosh(ts)-1); c=(np.exp(tb*c)-1)/(1-np.exp(-tb)); q=(hc*s[:,None]+h*c[:,None])/(hc+h); return ze+(ze+h)*q
S=Dataset(o.src); G=Dataset(o.grid); h=np.asarray(G['h'][:],float); m=np.asarray(G['mask_rho'][:])>0
if o.parent: P=tuple(map(float,o.parent.split(',')))
elif hasattr(S,'theta_s'): P=(float(S.theta_s),float(S.theta_b),float(S.hc))
else: raise SystemExit('parent levels unknown: give --parent theta_s,theta_b,hc')
NP=len(S.dimensions['s_rho']); print(f'parent N={NP} {P} -> nest N={o.N} {(o.ts,o.tb,o.hc)}')
D=Dataset(o.out,'w',format='NETCDF3_64BIT_OFFSET'); D.set_fill_off(); D.theta_s,D.theta_b,D.hc=o.ts,o.tb,o.hc; D.padding=' '*4000
for k,v in S.dimensions.items(): D.createDimension(k,o.N if k=='s_rho' else None if k=='bry_time' else len(v))      # see join_boundary.py
for k,v in S.variables.items(): D.createVariable(k,'f8',v.dimensions).setncatts({q:v.getncattr(q) for q in v.ncattrs() if q!='_FillValue'})      # all defined before any is written
E=dict(west=lambda x:x[:,:2].T,east=lambda x:x[:,:-3:-1].T,south=lambda x:x[:2],north=lambda x:x[:-3:-1]); mx=0; t0=time.time()
for k,v in S.variables.items():
    w=D[k]
    if 's_rho' not in v.dimensions: w[:]=v[:]; continue
    n,side=k.split('_')[0],k.split('_')[-1]; H=E[side](h); W=E[side](m); ze=np.asarray(S['zeta_'+side][:],float); normal=(n=='u')==(side in('west','east'))
    mid=lambda q:.5*(q[...,1:]+q[...,:-1])
    if n in('u','v'): H=H.mean(0) if normal else mid(H[0]); ze=ze if normal else mid(ze)
    else: H=H[0]
    X=np.asarray(v[:],float); Y=np.empty((X.shape[0],o.N,X.shape[2]))
    for t in range(X.shape[0]):
        zp=z(H,ze[t],NP,*P); zc=z(H,ze[t],o.N,o.ts,o.tb,o.hc)
        for i in range(X.shape[2]): Y[t,:,i]=np.interp(zc[:,i],zp[:,i],X[t,:,i])
        if n in('u','v'):
            b=np.asarray(S[f'{n}bar_{side}'][t],float); hz=np.diff(z(H,ze[t],o.N,o.ts,o.tb,o.hc,True),axis=0); c=b-(Y[t]*hz).sum(0)/hz.sum(0); Y[t]+=c*(np.abs(X[t]).max(0)>0); mx=max(mx,abs(c).max())
    if n=='salt' and (Y<0).any(): print(f'  {k}: {int((Y<0).sum())} values below 0 set to 0.01, lowest {Y.min():.2f}'); Y[Y<0]=.01     # not 0: check_case.py reads an exact 0 as a gap
    w[:]=Y; print(f'  {k} on the levels of the nest, {(time.time()-t0)/60:.1f} min',flush=True)
D.close(); print('largest depth-mean correction %.4f m/s'%mx)
