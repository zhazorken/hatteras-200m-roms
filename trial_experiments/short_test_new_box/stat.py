import sys,glob,numpy as np
from netCDF4 import Dataset
for D,I in zip(sys.argv[1::2],sys.argv[2::2]):
    fs=[f for f in sorted(glob.glob(D+'/out/*_his*.nc')) if f.split('.')[-2] not in('0','1')]; g=Dataset(I+'/grd.nc'); m=np.array(g['mask_rho'][:])>0
    for f in fs:
        d=Dataset(f)
        for k in range(len(d['ocean_time'])):
            T,S,u,v,z=[np.ma.filled(d[n][k],0) for n in('temp','salt','u','v','zeta')]
            if k in(0,len(d['ocean_time'])-1): 
                s=np.hypot(u[-1,1:-1,:-1],v[-1,:-1,1:-1]); e=np.r_[s[:5].ravel(),s[-5:].ravel(),s[:,:5].ravel(),s[:,-5:].ravel()]
                gy=np.gradient; vort=np.diff(v[-1],axis=1)[:, :]*np.array(g['pm'][1:,1:])-np.diff(u[-1],axis=0)*np.array(g['pn'][1:,1:]); r=abs(vort/np.array(g['f'][1:,1:])); mm=m[1:,1:]&m[:-1,1:]&m[1:,:-1]&m[:-1,:-1]; q=lambda a:np.sqrt((a**2).mean()); ed=np.zeros_like(mm); ed[:10]=ed[-10:]=1; ed[:,:10]=ed[:,-10:]=1
                print(D,f"{(d['ocean_time'][k]/86400-6709.0416667)*24:5.1f}h finite {np.isfinite(T).all() and np.isfinite(u).all()} T {T[:,m].min():.2f}..{T[:,m].max():.2f} S {S[:,m].min():.2f}..{S[:,m].max():.2f} max|u| {max(abs(u).max(),abs(v).max()):.2f} zeta {z[m].min():.2f}..{z[m].max():.2f} mean {z[m].mean():+.4f} vort/f rms inside {q(r[mm&(ed==0)]):.2f} edge {q(r[mm&(ed==1)]):.2f}")
