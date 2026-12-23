#!/usr/bin/env python3
"""Small synthetic coastal case with every input the kit can use (land, shelf, slope, front, river, tide, dyes)."""
import numpy as np, sys
from netCDF4 import Dataset
L,M,N,DX=64,80,20,1000.; THS,THB,HC=5.,2.,300.; G=9.81; F0=8.4e-5; T0=6700. # days since 2000
O=sys.argv[1] if len(sys.argv)>1 else 'inp'
x=(np.arange(L+2)-.5)*DX; y=(np.arange(M+2)-.5)*DX; X,Y=np.meshgrid(x,y); land=6
xs=np.maximum(X-land*DX,0); h=15+35*np.clip(xs/25e3,0,1)+650*.5*(1+np.tanh((xs-38e3)/7e3)); mask=(X>land*DX).astype(float); h=np.maximum(h,15)
jr=40; mask[jr-1:jr+2,land+1]=1.
R=('eta_rho','xi_rho')
def nc(fn,**dm):
    d=Dataset(f'{O}/{fn}','w',format='NETCDF3_64BIT_OFFSET')
    for k,v in dict(xi_rho=L+2,eta_rho=M+2,xi_u=L+1,eta_v=M+1,s_rho=N,s_w=N+1,**dm).items(): d.createDimension(k,v)
    return d
def put(d,n,dims,a,**at):
    v=d.createVariable(n,'f8',dims); v[...]=a
    for k,q in at.items(): setattr(v,k,q)
d=nc('grd.nc'); q=d.createVariable('spherical','S1',()); q[...]=b'T'
for n,a in dict(h=h,hraw=h,f=F0+0*h,pm=1/DX+0*h,pn=1/DX+0*h,lon_rho=-76+X/91e3,lat_rho=34.5+Y/111e3,angle=0*h,mask_rho=mask).items(): put(d,n,R,a)
put(d,'xl',(),L*DX); put(d,'el',(),M*DX); d.close()
s=(np.arange(1,N+1)-N-.5)/N; c=lambda s:(np.exp(THB*(1-np.cosh(THS*s))/(np.cosh(THS)-1))-1)/(1-np.exp(-THB)); zf=lambda s:h*(HC*s[:,None,None]+h*c(s)[:,None,None])/(HC+h)
z=zf(s); Hz=np.diff(zf((np.arange(N+1)-N)/N),axis=0)
# front: warm offshore, thermal-wind jet toward +eta, decaying downward
xf=land*DX+40e3; Lf=9e3; psi=lambda x_:Lf*np.logaddexp(0,2*(x_-xf)/Lf)/2; Hd=250.; V0=.8
v3=V0*.5*(1+np.tanh((X-xf)/Lf))*(1-.5*(1+np.tanh((X-xf-18e3)/Lf)))
ps=np.cumsum(v3,axis=1)*DX; ps-=ps[:,:1]; E=np.exp(z/Hd); zeta=F0*ps/G*mask
temp=8+15*E+ (1027.4*F0/G*ps*E/Hd)/.21; salt=35+1.0*E-.3*(1-np.clip(xs/30e3,0,1))
v=v3*E; vv=.5*(v[:,1:]+v[:,:-1])*(mask[1:]*mask[:-1]); hv=.5*(Hz[:,1:]+Hz[:,:-1]); vb=(vv*hv).sum(0)/hv.sum(0); uu=np.zeros((N,M+2,L+1))
gs=.5*(1+np.tanh((X-xf)/Lf))*np.ones((N,1,1)); st=dict(zeta=zeta,ubar=0*uu[0],vbar=vb,u=uu,v=vv,temp=temp*mask,salt=salt*mask)
D=dict(zeta=R,ubar=('eta_rho','xi_u'),vbar=('eta_v','xi_rho'),u=('s_rho','eta_rho','xi_u'),v=('s_rho','eta_v','xi_rho'),**{k:('s_rho',)+R for k in('temp','salt')})
d=nc('ini.nc',time=None); put(d,'ocean_time',('time',),[T0*86400],units='second')
for k in D: q=d.createVariable(k,'f8',('time',)+D[k]); q[0]=st[k]
d.close(); d=nc('bry.nc',bry_time=2); put(d,'bry_time',('bry_time',),[T0-1,T0+30],units='days')
for side,sl in dict(west=(slice(None),0),east=(slice(None),-1),south=(0,slice(None)),north=(-1,slice(None))).items():
    for k in D:
        zd=('s_rho',) if len(D[k])==3 else (); a=st[k][(slice(None),)*len(zd)+sl]; put(d,f'{k}_{side}',('bry_time',)+zd+(D[k][-2 if side in('west','east') else -1],),np.stack([a,a]))
d.close()
d=nc('frc.nc',time=2); put(d,'time',('time',),[T0-1,T0+30],units='days')
for k,dm,val in(('sustr',D['ubar'],0.),('svstr',D['vbar'],.03),('shflux',R,0.),('swflux',R,0.),('swrad',R,0.)): put(d,k,('time',)+dm,val)
d.close()
nt=49; t=T0+np.arange(nt)/24; day=np.maximum(np.sin(2*np.pi*(t%1-.25)),0); d=nc('bulk.nc',time=nt,rad_time=nt)
put(d,'time',('time',),t,units='days'); put(d,'rad_time',('rad_time',),t,units='days'); B=np.ones((nt,1,1))
for k,tm,val,un in(('uwnd','time',2*B,'m/s'),('vwnd','time',6*B,'m/s'),('Tair','time',19*B,'Celsius'),('qair','time',.010*B,'kg/kg'),('rain','rad_time',.2*B,'cm/day'),('lwrad','rad_time',350*B,'W/m^2'),('swrad','rad_time',700*day[:,None,None],'W/m^2')): put(d,k,(tm,)+R,np.broadcast_to(val,(nt,M+2,L+2)),units=un)
d.close()
d=nc('tide.nc',ntides=1); om=2*np.pi/(12.4206*3600); put(d,'omega',('ntides',),[om],units='rad/s'); A=.5
for k,dm in(('ssh',R),('u',D['ubar']),('v',D['vbar']),('pot',R)):
    put(d,k+'_Re',('ntides',)+dm,A if k=='ssh' else .1*Y/(M*DX) if k=='pot' else 0.); put(d,k+'_Im',('ntides',)+dm,0.)
d.close()
d=nc('river.nc',river_time=2,nriver=1,ntracers=2); put(d,'river_time',('river_time',),[T0-1,T0+30],units='days'); put(d,'river_volume',('river_time','nriver'),500.); put(d,'river_tracer',('river_time','ntracers','nriver'),np.array([[[18.],[1.]]]*2))
ix=0*h; fr=0*h; 
for j in(jr-1,jr,jr+1): ix[j,land]=1; fr[j,land]=1/3
put(d,'river_index',R,ix); put(d,'river_fraction',R,fr); d.close()
print('rx0 %.3f  hmin %.0f hmax %.0f  T %.1f-%.1f'%(max((abs(np.diff(h,axis=a))/(h.take(range(1,h.shape[a]),a)+h.take(range(h.shape[a]-1),a))).max() for a in(0,1)),h.min(),h.max(),temp[:,mask>0].min(),temp[:,mask>0].max()))
