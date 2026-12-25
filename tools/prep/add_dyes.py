#!/usr/bin/env python3
"""Add the two dyes (gsdye = Gulf Stream water, shelfdye = 1 - gsdye) to existing input files, in place.
  python add_dyes.py --ini ini.nc --bry bry.nc --frc frc.nc [--river river.nc] [--s0 35.0 --ds 0.6]
gsdye rises from 0 to 1 across salinity s0 with half-width ds.
With --grid grd.nc --depth 100, water is marked by place, not salinity: shelfdye = 1 where the bottom is shallower than 100 m
at the start (and at the edges at all times), gsdye = 1 elsewhere, with a smooth step of half-width 10 % of that depth. Rivers carry shelfdye=1. Surface dye flux = 0.
Keep copies: the files are changed."""
import argparse,os,numpy as np
from netCDF4 import Dataset
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
for a in('--ini','--bry','--frc','--river','--grid'): p.add_argument(a)
p.add_argument('--s0',type=float,default=35.0); p.add_argument('--ds',type=float,default=.6); p.add_argument('--depth',type=float,default=0.,help='mark by bottom depth, m; 0 = by salinity'); o=p.parse_args(); G=lambda S:.5*(1+np.tanh((S-o.s0)/o.ds))
if o.depth and not o.grid: p.error('--depth needs --grid')
if o.depth:
    with Dataset(o.grid) as d: h=np.ma.filled(d['h'][:],0.)
    H=.5*(1+np.tanh((h-o.depth)/(.1*o.depth))); EDGE=dict(west=H[:,0],east=H[:,-1],south=H[0],north=H[-1])
def add(d,n,dims,a):
    if n not in d.variables: d.createVariable(n,'f8',dims)
    d[n][...]=a
if o.ini:
    with Dataset(o.ini,'a') as d:
        S=np.ma.filled(d['salt'][:],0); q=(H if o.depth else G(S))*(S>1); add(d,'gsdye',d['salt'].dimensions,q); add(d,'shelfdye',d['salt'].dimensions,(1-q)*(S>1))
if o.bry:
    for f in o.bry.split(','):
        with Dataset(f,'a') as d:
            for k in [v for v in d.variables if v.startswith('salt_')]:
                S=np.ma.filled(d[k][:],0); q=(EDGE[k[5:]] if o.depth else G(S))*(S>1); add(d,'gsdye'+k[4:],d[k].dimensions,q); add(d,'shelfdye'+k[4:],d[k].dimensions,(1-q)*(S>1))
if o.frc:
    with Dataset(o.frc,'a') as d:
        if 'dye_time' not in d.dimensions: d.createDimension('dye_time',2)
        if 'dye_time' not in d.variables: v=d.createVariable('dye_time','f8',('dye_time',)); v.units='days'; v[:]=[0,40000]
        for n in('gsdye_flx','shelfdye_flx'): add(d,n,('dye_time','eta_rho','xi_rho'),0.)
if o.river:
    s=Dataset(o.river); T=np.ma.filled(s['river_tracer'][:],0)[:,:2]; X=np.concatenate([T,0*T[:,:1],0*T[:,:1]+1],1); tmp=o.river+'.tmp'; d=Dataset(tmp,'w',format='NETCDF3_64BIT_OFFSET')
    for k,v in s.dimensions.items(): d.createDimension(k,4 if k==s['river_tracer'].dimensions[1] else None if v.isunlimited() else len(v))
    for k,v in s.variables.items():
        if v.dtype.kind in 'SUO' or 'tracer' in k and k!='river_tracer': continue
        w=d.createVariable(k,'f8',v.dimensions); w.setncatts({a:v.getncattr(a) for a in v.ncattrs() if a!='_FillValue'}); w[...]=X if k=='river_tracer' else v[...]
    s.close(); d.close(); os.replace(tmp,o.river)
