"""Make observations out of the model itself, with a known offset, and check that the script recovers it."""
import csv,subprocess,sys,numpy as np; from netCDF4 import Dataset; from datetime import datetime,timedelta
G,H=sys.argv[1:3]; g=Dataset(G); d=Dataset(H); r=np.random.default_rng(0); lo,la,h=g['lon_rho'][:].data,g['lat_rho'][:].data,g['h'][:].data; N=d['temp'].shape[1]; s=(np.arange(1,N+1)-N-.5)/N; cs=(np.exp(2*(1-np.cosh(5*s))/(np.cosh(5)-1))-1)/(1-np.exp(-2)); t=d['ocean_time'][:].data; R=[]; E=datetime(2000,1,1); an=g['angle'][:].data
for _ in range(300): k,q,j,i=r.integers(len(t)),r.integers(1,N-1),r.integers(20,h.shape[0]-20),r.integers(20,h.shape[1]-20); z0=float(d['zeta'][k,j,i]); z=z0+(z0+h[j,i])*(300*s[q]+h[j,i]*cs[q])/(300+h[j,i]); R.append(((E+timedelta(seconds=float(t[k]))).isoformat(),lo[j,i],la[j,i],-z,float(d['temp'][k,q,j,i])-.5,'glider' if _%2 else 'mooring'))
R+=[(R[0][0],-60,30,5,10,'far'),('2001-01-01T00:00:00',lo[40,40],la[40,40],5,10,'early')]
with open('/tmp/o.csv','w',newline='') as f: w=csv.writer(f); w.writerow('time lon lat depth value name'.split()); w.writerows(R)
print(subprocess.run([sys.executable,'compare_obs.py','points',G,'/tmp/o.csv','/tmp/o2.csv','--var','temp',H],capture_output=True,text=True))
y=np.arange(la.min()-.1,la.max()+.1,.01); x=np.arange(lo.min()-.1,lo.max()+.1,.01); from scipy.interpolate import griddata
f=griddata((lo.ravel(),la.ravel()),np.ma.filled(d['temp'][0,-1],0).ravel(),tuple(np.meshgrid(x,y))); n=Dataset('/tmp/s.nc','w')
for k,v in dict(time=1,lat=len(y),lon=len(x)).items(): n.createDimension(k,v)
for k,v in(('lat',y),('lon',x)): q=n.createVariable(k,'f8',(k,)); q[:]=v
q=n.createVariable('time','f8',('time',)); q.units='seconds since 2000-01-01'; q[:]=t[0]+3600; q=n.createVariable('analysed_sst','f8',('time','lat','lon'),fill_value=-999.); q[0]=np.where(np.isfinite(f),f+273.15+.3,-999); n.close()
print(subprocess.run([sys.executable,'compare_obs.py','map',G,'/tmp/s.nc','/tmp/m.nc','--var','temp','--satvar','analysed_sst',H],capture_output=True,text=True))
