#!/usr/bin/env python3
"""Deepens the shallowest water of a grid: depth = max(depth, hmin). Estuaries stay open.   python shallow_fix.py GRID_IN GRID_OUT [--hmin 8] [--close-bay]
Why: with 100 levels in 5 m of water a layer is 5 cm thick, and the tide in the mouth of Chesapeake Bay blew up the 600 m run on 11 May 2018.
--close-bay (off unless asked for) also turns the bay and the lagoons north of it into land."""
import sys,numpy as np
from scipy.ndimage import label
def fix(lon,lat,h,mask,hmin=8.,close_bay=False):
    if not close_bay: return np.maximum(h,hmin),mask
    lon=np.where(lon>180,lon-360,lon); m=mask>0; line=np.interp(lat,[36.80,36.93,37.12,37.30,37.75],[-76.00,-76.00,-75.945,-75.90,-75.62])
    m&=~((lat>36.80)&(lat<37.75)&((lon<line)|((h<6)&(lat>36.93))))
    for _ in range(50):                      # dead ends and one-cell channels
        p=np.pad(m,1,mode='edge'); b=m&(((~p[1:-1,:-2])&(~p[1:-1,2:]))|((~p[:-2,1:-1])&(~p[2:,1:-1])))
        if not b.any(): break
        m=m&~b
    L,n=label(m); return np.maximum(h,hmin),(L==np.argmax(np.bincount(L[m]))).astype(float)
if __name__=='__main__':
    import argparse,shutil; from netCDF4 import Dataset
    a=argparse.ArgumentParser(); a.add_argument('src'); a.add_argument('dst'); a.add_argument('--hmin',type=float,default=8.); a.add_argument('--close-bay',action='store_true'); o=a.parse_args(); shutil.copyfile(o.src,o.dst)
    with Dataset(o.dst,'a') as d:
        g=lambda k:np.asarray(d[k][:],float); h,m=g('h'),g('mask_rho'); H,K=fix(g('lon_rho'),g('lat_rho'),h,m,o.hmin,o.close_bay); d['h'][:]=H; d['mask_rho'][:]=K
    w=K>0; print(f'{o.dst}: closed {int((m>0).sum()-w.sum())} cells, deepened {int((w&(H>h)).sum())} to {o.hmin:g} m, {int(w.sum())} wet cells left')
