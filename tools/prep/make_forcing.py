#!/usr/bin/env python3
"""Turn real forcing data into model input files for any nest grid. Uses roms-tools (pip install roms-tools).

  python make_forcing.py era5   GRID OUT.nc 2018-05-01 2018-05-10 [--src 'era5_*.nc']      no --src: streams from Google Cloud (pip install "roms-tools[stream]")
  python make_forcing.py tides  GRID OUT.nc --tpxo-grid grid_tpxo9v5a.nc --tpxo-h h_tpxo9.v5a.nc --tpxo-u u_tpxo9.v5a.nc
  python make_forcing.py rivers GRID OUT.nc 2018-05-01 2018-05-10 [--src file.nc]            no --src: Dai and Trenberth monthly
  python make_forcing.py ini    GRID OUT.nc 2018-05-01 --src 'glorys_*.nc'                   parent grid only
  python make_forcing.py bry    GRID OUT.nc 2018-05-01 2018-05-10 --src 'glorys_*.nc'        parent grid only

ERA5 needs u10 v10 t2m d2m ssr strd tp sst, plus sp or msl. Nests take ini/bry from their parent run, not from GLORYS.
All times are days since 2000-01-01, as in the 2 km run."""
import argparse,warnings,datetime as dt; warnings.filterwarnings('ignore')
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
a('what',choices=['era5','tides','rivers','ini','bry']); a('grid'); a('out'); a('start',nargs='?'); a('end',nargs='?'); a('--src'); a('--tpxo-grid'); a('--tpxo-h'); a('--tpxo-u'); a('--ntides',type=int,default=10); a('--N',type=int,default=100); a('--theta',default='5,2,300'); a('--no-correct',action='store_true',help='skip the ERA5 radiation bias correction')
def main():
    o=p.parse_args(); import roms_tools as rt,xarray as xr,numpy as np
    ts,tb,hc=map(float,o.theta.split(',')); g=rt.Grid(filename=o.grid,N=o.N,theta_s=ts,theta_b=tb,hc=hc); T=lambda s: dt.datetime.fromisoformat(s) if s else None; kw=dict(grid=g); t=dict(start_time=T(o.start),end_time=T(o.end))
    if o.what=='era5': f=rt.SurfaceForcing(**kw,**t,source=dict(name='ERA5',**({'path':o.src} if o.src else {})),type='physics',correct_radiation=not o.no_correct,coarse_grid_mode='never',use_dask=True)
    elif o.what=='tides': f=rt.TidalForcing(**kw,source=dict(name='TPXO',path=dict(grid=o.tpxo_grid,h=o.tpxo_h,u=o.tpxo_u)),ntides=o.ntides)
    elif o.what=='rivers': f=rt.RiverForcing(**kw,**t,**({'source':dict(name='DAI',path=o.src)} if o.src else {}))
    elif o.what=='ini': f=rt.InitialConditions(**kw,ini_time=T(o.start),source=dict(name='GLORYS',path=o.src))
    else: f=rt.BoundaryForcing(**kw,**t,source=dict(name='GLORYS',path=o.src),boundaries=dict(south=True,east=True,north=True,west=True))
    if o.what in('era5','tides','rivers','bry'):
        print({k:v.dims for k,v in f.ds.variables.items()})
    f.save(o.out) if o.what in('ini','bry') else finish(f,o.out,o.what)
def finish(f,out,what):
    import os; q=f.save(out,group=False) if what=='era5' else f.save(out); q=[str(x) for x in (q if isinstance(q,(list,tuple)) else [q])]
    if len(q)==1 and q[0]!=out: os.replace(q[0],out); q=[out]
    print('wrote',*q)
if __name__=='__main__': main()
