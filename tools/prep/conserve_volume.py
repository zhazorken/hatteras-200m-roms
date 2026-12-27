#!/usr/bin/env python3
"""Volume-conservation correction for nest boundaries (Mason et al. 2010, Ocean Modelling 35, 1-15).
  python conserve_volume.py CHILD_GRD.nc BRY.nc [--window 25] [--check]
One uniform velocity per record is removed from the flow normal to all open edges (u, ubar, v, vbar), so no net volume
enters. --window HOURS corrects only the running mean over that many hours, which keeps tidal filling and draining:
use 25 when the parent has tides, 0 (default) when it has none. --check only reports. The file is changed in place."""
import argparse,numpy as np
from netCDF4 import Dataset
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
a('grid'); a('bry'); a('--window',type=float,default=0.); a('--check',action='store_true'); o=p.parse_args()
G=Dataset(o.grid); g={k:np.asarray(G[k][:],float) for k in('h','mask_rho','pm','pn')}; B=Dataset(o.bry,'r' if o.check else 'a'); t=np.asarray(B['bry_time'][:],float)*24
E=dict(west=(1,'u',lambda x:x[:,:2].T,'pn'),east=(-1,'u',lambda x:x[:,-2:].T,'pn'),south=(1,'v',lambda x:x[:2],'pm'),north=(-1,'v',lambda x:x[-2:],'pm'))
def flux():
    Q=0;A=0;M={}
    for s,(sg,c,T,m) in E.items():
        n=f'{c}bar_{s}'
        if n not in B.variables: continue
        H=T(g['h']).mean(0)+np.ma.filled(B['zeta_'+s][:],0); w=T(g['mask_rho']).prod(0)/T(g[m]).mean(0); w[[0,-1]]=0; M[s]=(sg,c,T(g['mask_rho']).prod(0)); Q=Q+sg*(np.ma.filled(B[n][:],0)*H*w).sum(1); A=A+(H*w).sum(1)
    return Q,A,M
Q,A,M=flux(); area=(g['mask_rho']/g['pm']/g['pn'])[1:-1,1:-1].sum(); say=lambda w,Q:print(f'{w}: mean net inflow {Q.mean()/1e6:+.4f} Sv, or {Q.mean()/area*86400:+.2f} m/day of sea level'); say('before',Q)
if not o.check:
    if o.window>0:
        k=(np.abs(t[:,None]-t[None])<=o.window/2).astype(float); L=(k*Q).sum(1)/k.sum(1); f=(t>=t[0]+o.window/2)&(t<=t[-1]-o.window/2)
        if f.any(): L=np.interp(t,t[f],L[f])   # half windows at the ends would remove part of the tide: hold the last full one
        if t[-1]-t[0]<o.window: print(f'note: file spans {t[-1]-t[0]:.1f} h, less than the window; its mean is removed')
    else: L=Q
    U=L/A
    for s,(sg,c,m) in M.items():
        for n in(f'{c}bar_{s}',f'{c}_{s}'): x=np.ma.filled(B[n][:],0); B[n][:]=x-(sg*U).reshape((-1,)+(1,)*(x.ndim-1))*m
    print('correction: up to %.2f mm/s'%(abs(U).max()*1e3)); say('after ',flux()[0])
    if 'padding' in B.ncattrs(): B.delncattr('padding')      # leaves room for the next line, so the data need not move
    B.volume_correction=f'window {o.window} h'
B.close()
