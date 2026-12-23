import shutil,sys,numpy as np; from netCDF4 import Dataset; from scipy.ndimage import gaussian_filter
def cp(n):
    import os; shutil.rmtree('v_'+n,ignore_errors=True); shutil.copytree('in400','v_'+n); return 'v_'+n+'/'
cp('base')
c=cp('twin')
with Dataset(c+'ini.nc','a') as d: t=d['temp'][:]; d['temp'][:]=t+.01*np.random.default_rng(1).standard_normal(t.shape)*(t!=0)
c=cp('nowind'); 
with Dataset(c+'frc.nc','a') as d: d['svstr'][:]=0
c=cp('wind4')
with Dataset(c+'frc.nc','a') as d: d['svstr'][:]=.12
c=cp('windrev')
with Dataset(c+'frc.nc','a') as d: d['svstr'][:]=-.12
c=cp('cooling')
with Dataset(c+'frc.nc','a') as d: d['shflux'][:]=-400
c=cp('tides'); g=Dataset(c+'grd.nc'); M,L=g['h'].shape; d=Dataset(c+'tide.nc','w',format='NETCDF3_64BIT_OFFSET')
for k,v in dict(ntides=1,eta_rho=M,xi_rho=L,xi_u=L-1,eta_v=M-1).items(): d.createDimension(k,v)
v=d.createVariable('omega','f8',('ntides',)); v[:]=2*np.pi/(12.4206*3600)
for k,dm,a in(('ssh',('eta_rho','xi_rho'),.45),('u',('eta_rho','xi_u'),0),('v',('eta_v','xi_rho'),0)):
    for r in('Re','Im'): v=d.createVariable(f'{k}_{r}','f8',('ntides',)+dm); v[:]=a if r=='Re' else 0
d.close()
