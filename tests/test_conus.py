"""CONUS404 converter against a synthetic file on the real projection with known fields."""
import numpy as np,xarray as xr,pandas as pd,subprocess,sys; sys.path.insert(0,'../tools/prep'); from conus404 import lcc
from netCDF4 import Dataset; from scipy.optimize import fsolve
x0,y0=1650e3,-420e3; X,Y=np.meshgrid(x0+4e3*np.arange(120),y0+4e3*np.arange(110)); r=np.radians
a,b,c=r(30.),r(50.),r(39.100006); T=lambda q:np.tan(np.pi/4+q/2); n=np.log(np.cos(a)/np.cos(b))/np.log(T(b)/T(a)); F=6370e3*np.cos(a)*T(a)**n/n; r0=F/T(c)**n; R=np.hypot(X,r0-Y); th=np.arctan2(X,r0-Y); lon=-97.9+np.degrees(th/n); lat=np.degrees(2*np.arctan((F/R)**(1/n))-np.pi/2)
assert np.allclose(lcc(lon,lat),(X,Y),atol=.1); print('source covers',lon.min().round(1),lon.max().round(1),lat.min().round(1),lat.max().round(1))
al=n*r(lon+97.9)*-1; ca,sa=np.cos(al),np.sin(al)   # WRF: alpha = cone*(lon0-lon)
land=(lon<-75.93).astype(float); t=pd.date_range('2018-05-05T18','2018-05-07T06',freq='h'); N=len(t); ue,vn=3+0*lon,7+0*lon; ug,vg=ue*ca+vn*sa,vn*ca-ue*sa
o=np.ones((N,1,1)); k=np.arange(N)[:,None,None]; T2=273.15+18+.5*(lat-34.5)+8*land; f=lambda q:(('time','y','x'),(q*o).astype('f8'))
xr.Dataset(dict(U10=f(ug),V10=f(vg),T2=f(T2),TD2=f(T2*0+273.15+14),PSFC=f(0*lon+101500),ACSWDNB=f(300*3600*k*(1+0*lon)),ACSWUPB=f(20*3600*k*(1+0*lon)),ACLWDNB=f(340*3600*k*(1+0*lon)),PREC_ACC_NC=f(0*lon+.5),LANDMASK=(('y','x'),land),COSALPHA=(('y','x'),ca),SINALPHA=(('y','x'),sa),lat=(('y','x'),lat),lon=(('y','x'),lon)),coords=dict(time=t)).set_coords(['lat','lon']).to_netcdf('raw/conus.nc')
print(subprocess.run([sys.executable,'../tools/prep/conus404.py','inp/grd.nc','raw/cbulk.nc','2018-05-06','2018-05-07','--src','raw/conus.nc'],capture_output=True,text=True).stdout[-200:])
d=Dataset('raw/cbulk.nc'); g=Dataset('inp/grd.nc'); m=g['mask_rho'][:]>0; la=g['lat_rho'][:]
for v,e in(('uwnd',3),('vwnd',7),('swrad',280),('lwrad',340),('rain',1.2)): q=d[v][5]; print(v,'error',float(abs(q-e).max()))
print('Tair error on water',float(abs(d['Tair'][5]-(18+.5*(la-34.5)))[m].max()),'C (land air is 8 C warmer)','qair',float(d['qair'][5].mean()),'times',d['time'][:2],d['rad_time'][:2])
