#!/usr/bin/env python3
"""Input files for the process-isolation experiments.
  python variants.py lowpass IN.nc OUT.nc --days 30          smooth every time-varying field (inflow variability off / synoptic wind off)
        [--only uwnd,vwnd]                                    only these variables; the rest are copied
  python variants.py smoothgrid GRD.nc OUT.nc --km 20        smooth the depths (land mask kept)
Low-pass: running Gaussian with the given width as its half-power period; ends use what data exist.
Tides off, and any other switch, is a make_case.py setting, not a file. Low-passing WIND lowers the mean stress as well:
stress goes as speed squared, so report the change in mean stress with the result, or low-pass stress instead."""
import argparse,numpy as np
from netCDF4 import Dataset
from scipy.ndimage import gaussian_filter
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
a('what',choices=['lowpass','smoothgrid']); a('src'); a('out'); a('--days',type=float,default=30.); a('--km',type=float,default=20.); a('--only',default=''); o=p.parse_args()
s=Dataset(o.src); s.set_auto_mask(False); d=Dataset(o.out,'w',format='NETCDF3_64BIT_OFFSET' if s.data_model.startswith('NETCDF3') else 'NETCDF4')
for k,v in s.dimensions.items(): d.createDimension(k,None if v.isunlimited() else len(v))
d.setncatts({k:s.getncattr(k) for k in s.ncattrs()}); d.variant=f'{o.what} days={o.days} km={o.km} only={o.only or "all"}'; only=set(filter(None,o.only.split(',')))
def tvar(v):
    x=v.dimensions[0] if v.dimensions else ''; return x if x.endswith('time') and v.name!=x and v.ndim>1 and x in s.variables else None
for k,v in s.variables.items():
    f=getattr(v,'_FillValue',None); w=d.createVariable(k,v.dtype,v.dimensions,**({'fill_value':f} if f is not None else {})); w.setncatts({q:v.getncattr(q) for q in v.ncattrs() if q!='_FillValue'}); t=tvar(v)
    if o.what=='lowpass' and t and (not only or k in only):
        T=np.asarray(s[t][:],float); sig=np.sqrt(np.log(2))*o.days/(2*np.pi)   # half power (|H|^2=1/2) at period = days
        X=np.asarray(v[:],float); K=np.exp(-.5*((T[:,None]-T[None])/sig)**2); g=np.gradient(T) if len(T)>1 else np.ones(1); K*=g; K/=K.sum(1,keepdims=True); w[:]=np.tensordot(K,X,1)
    elif o.what=='smoothgrid' and k=='h':
        n=o.km*1e3*float(np.mean(s['pm'][:])); h=np.asarray(v[:],float); w[:]=np.exp(gaussian_filter(np.log(h),n/2.355,mode='nearest')); print('depth rms change %.0f m'%np.sqrt(np.mean((np.asarray(w[:])-h)**2)))
    else: w[...]=v[...]
d.close(); print('wrote',o.out)
