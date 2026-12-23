"""500 m child of the synthetic case. Its west side is land; north and south sides cross the coast."""
import numpy as np; from netCDF4 import Dataset
L,M,DX=80,60,500.; x=2000+(np.arange(L+2)-.5)*DX; y=20000+(np.arange(M+2)-.5)*DX; X,Y=np.meshgrid(x,y); xs=np.maximum(X-6e3,0); h=np.maximum(15+35*np.clip(xs/25e3,0,1)+650*.5*(1+np.tanh((xs-38e3)/7e3)),15)
mask=(X>5000.).astype(float)   # coast 1 km farther west than in the parent: some wet child points sit on parent land
d=Dataset('inp/child_grd.nc','w',format='NETCDF3_64BIT_OFFSET')
for k,v in dict(xi_rho=L+2,eta_rho=M+2,xi_u=L+1,eta_v=M+1).items(): d.createDimension(k,v)
q=d.createVariable('spherical','S1',()); q[...]=b'T'
for n,a in dict(h=h,hraw=h,f=8.4e-5+0*h,pm=1/DX+0*h,pn=1/DX+0*h,lon_rho=-76+X/91e3,lat_rho=34.5+Y/111e3,angle=0*h,mask_rho=mask).items(): v=d.createVariable(n,'f8',('eta_rho','xi_rho')); v[:]=a
for n,a in(('xl',L*DX),('el',M*DX)): v=d.createVariable(n,'f8',()); v[...]=a
d.close()
