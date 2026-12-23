import glob,re,numpy as np; from netCDF4 import Dataset
from scipy.ndimage import map_coordinates as mc
F=lambda p:[x for x in sorted(glob.glob(p)) if not re.search(r'\.\d\.nc$',x)]
p=Dataset(F('c_parent/out/*_his*')[-1]); tp=p['ocean_time'][:]; C=[Dataset(x) for x in F('c_child/out/*_his*')]; m=Dataset('inp/child_grd.nc')['mask_rho'][:]>0; pm=Dataset('inp/grd.nc')['mask_rho'][:]<1
Y,X=np.mgrid[:62,:82]; jp=(20000+(Y-.5)*500)/1000+.5; ip=(2000+(X-.5)*500)/1000+.5
for t in(3600.,3*3600.,5*3600.):
    c,a=[(d,k) for d in C for k in range(len(d['ocean_time'])) if abs(d['ocean_time'][k]-6700*86400-t)<1][0]; b=int(np.argmin(abs(tp-6700*86400-t))); o=[]
    for v in('zeta','temp','gsdye'):
        A=np.ma.filled(p[v][b],0); A=A if v=='zeta' else A[-1]; W=mc((~pm).astype(float),[jp,ip],order=1); q=mc(np.where(pm,0,A),[jp,ip],order=1)/np.maximum(W,1e-9); B=np.ma.filled(c[v][a],0); B=B if v=='zeta' else B[-1]; k=m&(W>.99); o.append(f'{v} rms {np.sqrt(np.mean((q-B)[k]**2)):.4f}')
    T=c['temp'][a].data[:,m]; D=(c['gsdye'][a]+c['shelfdye'][a]).data[:,m]; print('hour',t/3600,o,'child T %.2f to %.2f'%(T.min(),T.max()),'dye sum error %.1e'%abs(D-1).max())
