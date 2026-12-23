#!/usr/bin/env python3
"""Inputs for the 200 m Hatteras shelf-break test nest (UCLA-ROMS).
REAL, from the 2 km run: bathymetry, hourly surface u, v, T, S (15 May 2018).
RECONSTRUCTED: everything below the surface.
  psi_s = streamfunction of the 2 km surface flow (least squares, drops divergence)
  psi(x,z) = psi_s exp(z/H);  velocity and density follow from geostrophy + thermal wind
  T from density (thermal expansion alpha(T)); real SST/SSS patterns blended into the top ~40 m
Not included: tides, heat flux, wind events, a real deep ocean."""
import json, sys, numpy as np
from netCDF4 import Dataset
from scipy.sparse import coo_matrix, vstack
from scipy.sparse.linalg import lsqr
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import map_coordinates, distance_transform_edt, gaussian_filter
U='/mnt/user-data/uploads/DesktopOct/'; GRD=U+'June25Desktop/ucla_roms/roms-tools-python/eastcoast_grid.nc'; RND=U+'NSF25OCE/eastcoast_rnd.20180515010000.nc'
LON0,LAT0,ANG=-75.55,34.70,np.radians(-33.66); DX=float(sys.argv[1]); L,M,N=int(40e3/DX),int(51.2e3/DX),32
THS,THB,HC=5.,2.,300.; H=350.; RHO0=1027.4; G=9.81; OM=7.2921e-5; ML=40.
g=Dataset(GRD); lon=np.array(g['lon_rho'][:]); lon=np.where(lon>180,lon-360,lon); lat=np.array(g['lat_rho'][:])
KX=111.2e3*np.cos(np.radians(LAT0)); KY=111.2e3
X=(lon-LON0)*KX; Y=(lat-LAT0)*KY
jj,ii=np.where(np.hypot(X,Y)<75e3); J0,J1,I0,I1=jj.min(),jj.max()+1,ii.min(),ii.max()+1; s=np.s_[J0:J1,I0:I1]
X,Y=X[s],Y[s]; hp=np.array(g['h'][s]); mp=np.array(g['mask_rho'][s])>0; ny,nx=X.shape
# child grid, rho points incl. boundary points
xr=(np.arange(L+2)-(L+1)/2)*DX; yr=(np.arange(M+2)-(M+1)/2)*DX; A,B=np.meshgrid(xr,yr)
xc=A*np.cos(ANG)-B*np.sin(ANG); yc=A*np.sin(ANG)+B*np.cos(ANG); clon=LON0+xc/KX; clat=LAT0+yc/KY
Jp,Ip=np.mgrid[:ny,:nx]; f_i=LinearNDInterpolator(np.c_[X.ravel(),Y.ravel()],np.c_[Jp.ravel(),Ip.ravel()].astype(float))
idx=f_i(np.c_[xc.ravel(),yc.ravel()]).T; assert np.isfinite(idx).all()
def fill(a):
    k=distance_transform_edt(~mp,return_distances=False,return_indices=True); return a[tuple(k)]
to_c=lambda a,o=3: map_coordinates(fill(a),idx,order=o,mode='nearest').reshape(xc.shape)
h=to_c(hp,1); h=gaussian_filter(h,6000./DX); mask=(to_c(mp.astype(float),1)>0.5).astype(float); h=np.maximum(h,10)
rx=max((np.abs(np.diff(h,axis=a))/(h.take(range(1,h.shape[a]),a)+h.take(range(h.shape[a]-1),a))).max() for a in(0,1))
fc=2*OM*np.sin(np.radians(clat))
sc=(np.arange(1,N+1)-N-.5)/N; cs=(1-np.cosh(THS*sc))/(np.cosh(THS)-1); Cs=(np.exp(THB*cs)-1)/(1-np.exp(-THB))
sw=(np.arange(N+1)-N)/N; cw=(1-np.cosh(THS*sw))/(np.cosh(THS)-1); Cw=(np.exp(THB*cw)-1)/(1-np.exp(-THB))
z_r=h*(HC*sc[:,None,None]+h*Cs[:,None,None])/(HC+h); z_w=h*(HC*sw[:,None,None]+h*Cw[:,None,None])/(HC+h); Hz=np.diff(z_w,axis=0)
# streamfunction operator on the parent patch (xi,eta components; dx=dy~2 km)
r=Dataset(RND); pm=np.array(g['pm'][s]); pn=np.array(g['pn'][s]); n=ny*nx; id_=np.arange(n).reshape(ny,nx)
mv=mp[:,1:]&mp[:,:-1]; mu=mp[1:]&mp[:-1]                       # edges with water both sides
def D(a,b,w): k=np.arange(a.size); return coo_matrix((np.r_[-w,w],(np.r_[k,k],np.r_[a,b])),(a.size,n)).tocsr()
Dx=D(id_[:,:-1][mv],id_[:,1:][mv],.5*(pm[:,1:]+pm[:,:-1])[mv]); Dy=D(id_[:-1][mu],id_[1:][mu],.5*(pn[1:]+pn[:-1])[mu]); OP=vstack([Dx,-Dy]).tocsr()*2000
a_t,b_t=.8e-4,.0425e-4; rhoT=lambda T:-RHO0*(a_t*T+b_t*T*T); Tinv=lambda q:(-a_t+np.sqrt(np.maximum(a_t**2-4*b_t*q/RHO0,1e-12)))/(2*b_t)
def state(k):
    u=np.array(r['u_surf'][k]); v=np.array(r['v_surf'][k]); T0=np.array(r['t_surf'][k][s]); S0=np.array(r['s_surf'][k][s])
    ur=.5*(u[:,1:]+u[:,:-1]); ur=np.pad(ur,((0,0),(1,1)),'edge')[s]; vr=.5*(v[1:]+v[:-1]); vr=np.pad(vr,((1,1),(0,0)),'edge')[s]
    vx=(.5*(vr[:,1:]+vr[:,:-1]))[mv]; uy=(.5*(ur[1:]+ur[:-1]))[mu]; b=np.r_[vx,uy]*2000
    ps=lsqr(OP,b,iter_lim=1500,atol=1e-9,btol=1e-9)[0].reshape(ny,nx); ps-=ps[mp].mean(); res=np.sqrt(np.mean((OP@ps.ravel()-b)**2))/np.sqrt(np.mean(b**2))
    p=to_c(ps); sst=to_c(T0,1); sss=to_c(S0,1); f0=fc.mean()
    F=np.exp(z_r/H); rho_p=-(RHO0*f0/G)*p*F/H; Tbg=5+17*F
    Td=Tinv(rhoT(Tbg)+rho_p); w=np.exp(-(z_r/ML)**2); T=Td+(sst-Td)*w; Sd=35+1.2*np.exp(z_r/H); S=Sd+(sss-Sd)*w
    zeta=f0*p/G; py=np.gradient(p,DX,axis=0); px=np.gradient(p,DX,axis=1)
    Uu=.5*((-py)[:,1:]+(-py)[:,:-1]); Vv=.5*(px[1:]+px[:-1])
    zu=.5*(z_r[:,:,1:]+z_r[:,:,:-1]); zv=.5*(z_r[:,1:]+z_r[:,:-1]); hu=.5*(Hz[:,:,1:]+Hz[:,:,:-1]); hv=.5*(Hz[:,1:]+Hz[:,:-1])
    uu=Uu*np.exp(zu/H)*(mask[:,1:]*mask[:,:-1]); vv=Vv*np.exp(zv/H)*(mask[1:]*mask[:-1])
    return dict(zeta=zeta*mask,u=uu,v=vv,ubar=(uu*hu).sum(0)/hu.sum(0),vbar=(vv*hv).sum(0)/hv.sum(0),temp=T*mask,salt=S*mask),res
def nc(fn,extra={}):
    d=Dataset(fn,'w',format='NETCDF3_64BIT_OFFSET')
    for k,v in dict(xi_rho=L+2,eta_rho=M+2,xi_u=L+1,eta_v=M+1,s_rho=N,s_w=N+1,**extra).items(): d.createDimension(k,v)
    return d
def put(d,n,dims,a,**at):
    v=d.createVariable(n,'f8',dims); v[:]=a
    for k,x in at.items(): setattr(v,k,x)
R=('eta_rho','xi_rho')
d=nc('nc200_grd.nc'); d.title='200 m Hatteras shelf-break TEST nest; depths interpolated from the 2 km grid'
q=d.createVariable('spherical','S1',()); q[...]=b'T'
for n_,a in dict(h=h,hraw=h,f=fc,pm=np.full_like(h,1/DX),pn=np.full_like(h,1/DX),lon_rho=clon,lat_rho=clat,angle=np.full_like(h,ANG),mask_rho=mask).items(): put(d,n_,R,a)
put(d,'xl',(),(L)*DX); put(d,'el',(),M*DX); d.close()
recs=[0,3,6,9,12,15,18,21,23]; tsec=np.array(r['ocean_time'][recs]); st=[]
for k in recs: a,res=state(k); st.append(a); print('hour',k,'streamfunction misfit %.2f'%res,flush=True)
dims=dict(zeta=R,ubar=('eta_rho','xi_u'),vbar=('eta_v','xi_rho'),u=('s_rho','eta_rho','xi_u'),v=('s_rho','eta_v','xi_rho'),temp=('s_rho',)+R,salt=('s_rho',)+R)
d=nc('nc200_ini.nc',{'time':None}); put(d,'ocean_time',('time',),[tsec[0]],units='second')
for n_ in dims:
    v=d.createVariable(n_,'f8',('time',)+dims[n_]); v[0]=st[0][n_]
d.theta_s,d.theta_b,d.hc=THS,THB,HC; d.close()
d=nc('nc200_bry.nc',{'bry_time':len(recs)+1}); tb=np.r_[tsec,tsec[-1]+10*86400]/86400; put(d,'bry_time',('bry_time',),tb,units='days')
sl=dict(west=(slice(None),0),east=(slice(None),-1),south=(0,slice(None)),north=(-1,slice(None)))
for side,x in sl.items():
    for n_ in dims:
        ax=dims[n_][-2] if side in('west','east') else dims[n_][-1]; z=('s_rho',) if len(dims[n_])==3 else ()
        a=[q_[n_][(slice(None),)*len(z)+x] for q_ in st]; put(d,n_+'_'+side,('bry_time',)+z+(ax,),np.array(a+[a[-1]]))
d.close()
d=nc('nc200_frc.nc',{'time':2}); put(d,'time',('time',),[tb[0]-1,tb[0]+30],units='days')
tau=0.03 # N/m2, upwelling-favorable, along +eta (toward NE)
for n_,dm,val in(('sustr',('eta_rho','xi_u'),0.),('svstr',('eta_v','xi_rho'),tau),('shflux',R,0.),('swflux',R,0.),('swrad',R,0.)): put(d,n_,('time',)+dm,val)
d.close()
a=st[0]; T=a['temp'];wet=mask>0; rr=rhoT(T)+RHO0*7.6e-4*a['salt']; inv=((np.diff(rr,axis=0)>1e-3)&wet).sum()/((N-1)*wet.sum())
info=dict(hmin=float(h[wet].min()),hmax=float(h.max()),rx0=float(rx),wet=float(wet.mean()),umax=float(max(abs(a['u']).max(),abs(a['v']).max())),T=[float(T[:,wet].min()),float(T[:,wet].max())],zeta=[float(a['zeta'].min()),float(a['zeta'].max())],inverted_cells=float(inv),dt2d_limit=float(DX/np.sqrt(2*G*h.max())),Hz_top=[float(Hz[-1].min()),float(Hz[-1].max())],Hz_bot_max=float(Hz[0].max()))
json.dump(info,open('info.json','w'),indent=1); print(info)
