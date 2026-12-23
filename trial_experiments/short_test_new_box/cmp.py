import sys,glob,numpy as np
from netCDF4 import Dataset
from scipy.interpolate import LinearNDInterpolator
D,I=sys.argv[1:3]; U='/mnt/user-data/uploads/DesktopOct/'; P=Dataset(U+'June25Desktop/ucla_roms/roms-tools-python/eastcoast_grid.nc'); r=Dataset(U+'NSF25OCE/eastcoast_rnd.20180515010000.nc'); g=Dataset(I+'/grd.nc')
lon,lat,m,an=[np.array(g[v][:]) for v in('lon_rho','lat_rho','mask_rho','angle')]; pl=(np.array(P['lon_rho'][:])+180)%360-180; pa=np.array(P['lat_rho'][:]); pan=np.array(P['angle'][:]); pm=np.array(P['mask_rho'][:])>0
b=(pl>lon.min()-.3)&(pl<lon.max()+.3)&(pa>lat.min()-.3)&(pa<lat.max()+.3)&pm; pts=np.c_[pl[b],pa[b]]; m=m>0
from scipy.spatial import Delaunay
tri=Delaunay(pts); IP=lambda a:LinearNDInterpolator(tri,a[b])(lon,lat)
def par(k):
    u,v=np.ma.filled(r['u_surf'][k],0),np.ma.filled(r['v_surf'][k],0); a=np.pad(.5*(u[:,1:]+u[:,:-1]),((0,0),(1,1)),'edge'); c=np.pad(.5*(v[1:]+v[:-1]),((1,1),(0,0)),'edge'); return IP(a*np.cos(pan)-c*np.sin(pan)),IP(a*np.sin(pan)+c*np.cos(pan)),IP(np.array(r['t_surf'][k]))
fs=[f for f in sorted(glob.glob(D+'/out/*_his*.nc')) if f.split('.')[-2] not in('0','1')]; tp=np.array(r['ocean_time'][:]); p0=par(0); inn=np.zeros_like(m); w=int(sys.argv[3]) if len(sys.argv)>3 else 12; inn[w:-w,w:-w]=1; m=m&inn
f=lambda a:np.sqrt(np.nanmean(a[m]**2))
for q in fs:
    d=Dataset(q)
    for k,t in enumerate(d['ocean_time'][:]):
        i=abs(tp-t).argmin(); 
        if abs(tp[i]-t)>200: continue
        u,v=np.ma.filled(d['u'][k,-1],0),np.ma.filled(d['v'][k,-1],0); a=np.pad(.5*(u[:,1:]+u[:,:-1]),((0,0),(1,1)),'edge'); c=np.pad(.5*(v[1:]+v[:-1]),((1,1),(0,0)),'edge'); ue,vn=a*np.cos(an)-c*np.sin(an),a*np.sin(an)+c*np.cos(an); T=np.ma.filled(d['temp'][k,-1],0); p=par(i)
        s1,s2=np.hypot(ue,vn),np.hypot(p[0],p[1]); ok=m&np.isfinite(s2)
        print(f"{(t-tp[0])/3600:5.1f} h  speed corr {np.corrcoef(s1[ok],s2[ok])[0,1]:.3f}  vel rms diff {np.sqrt(f(ue-p[0])**2+f(vn-p[1])**2):.3f} (2 km change since start {np.sqrt(f(p0[0]-p[0])**2+f(p0[1]-p[1])**2):.3f})  max {s1[m].max():.2f}/{np.nanmax(s2[m]):.2f}  SST rms diff {f(T-p[2]):.2f} (change {f(p0[2]-p[2]):.2f}) mean diff {np.nanmean((T-p[2])[m]):+.2f}")
