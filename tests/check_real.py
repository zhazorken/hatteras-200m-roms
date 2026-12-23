import glob,re,numpy as np
from netCDF4 import Dataset
F=lambda c,k:[Dataset(x) for x in sorted(glob.glob(f'c_{c}/out/c_{c}_{k}*')) if not re.search(r'\.\d\.nc$',x)]
z,t=[np.concatenate([d[v][:] for d in F('real','his')]) for v in('zeta','ocean_time')]; w=1.405189e-4; A=np.c_[np.cos(w*t),np.sin(w*t),t*0+1][6:]; c=np.linalg.lstsq(A,z[6:,40,60],rcond=None)[0]; T=Dataset('raw/tide.nc'); r,i=[float(T[v][0,40,60]) for v in('ssh_Re','ssh_Im')]
print('tide: model %.3f m at %.1f deg; forcing file %.3f m at %.1f deg'%(np.hypot(*c[:2]),np.degrees(np.arctan2(-c[1],c[0])),np.hypot(r,i),np.degrees(np.arctan2(i,r))))
s=F('real','flx_his')[0]; q=s['shflx'][:,40,50]*1027.4*3985; print('net heat by hour W/m2',np.round(q).astype(int)); print('stress N/m2 %.3f'%(s['svstr'][5,40,50]*1027.4))
