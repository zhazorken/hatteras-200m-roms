"""Test inputs for the new 200 m box or a piece of it.
 python gen.py OUT N coarsen F            whole box, F x F cells averaged
 python gen.py OUT N crop J0 I0 NY NX     piece of the real 200 m grid, unchanged
REAL: grid, depth, coast, hourly surface u v T S of 15 May 2018 (2 km run). RECONSTRUCTED: all below the surface
(streamfunction x exp(z/550 m), thermal wind). Weather: constant placeholder."""
import sys,os,numpy as np
from netCDF4 import Dataset
from scipy.sparse import coo_matrix,vstack,identity
from scipy.sparse.linalg import splu
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import map_coordinates,distance_transform_edt
out,N,mode=sys.argv[1],int(sys.argv[2]),sys.argv[3]; A=list(map(int,sys.argv[4:])); os.makedirs(out,exist_ok=True)
U='/mnt/user-data/uploads/DesktopOct/'; GRD=U+'June25Desktop/ucla_roms/roms-tools-python/eastcoast_grid.nc'; RND=U+'NSF25OCE/eastcoast_rnd.20180515010000.nc'
G=Dataset('/home/claude/nest/prod_n/nc200_grd.nc'); V=['h','lon_rho','lat_rho','mask_rho','angle','f','pm','pn']; g={v:np.array(G[v][:],float) for v in V}; g['lon_rho']=(g['lon_rho']+180)%360-180
if mode=='crop': j,i,ny,nx=A; g={k:a[j:j+ny+2,i:i+nx+2].copy() for k,a in g.items()}
else:
    F=A[0]; q={}
    for k,a in g.items():
        b=a[1:-1,1:-1]; b=b.reshape(b.shape[0]//F,F,b.shape[1]//F,F).mean((1,3)); q[k]=np.pad(b,1,'reflect',reflect_type='odd') if k in('lon_rho','lat_rho','angle','f') else np.pad(b,1,'edge')
    q['mask_rho']=(q['mask_rho']>.5).astype(float); q['pm']/=F; q['pn']/=F; g=q
    # drop water bodies cut off from the sea
    from scipy.ndimage import label
    l,n=label(g['mask_rho']>.5); g['mask_rho']=(l==1+np.argmax([(l==t).sum() for t in range(1,n+1)])).astype(float)
h,m,lon,lat=g['h'],g['mask_rho'],g['lon_rho'],g['lat_rho']; M,L=h.shape[0]-2,h.shape[1]-2; R=('eta_rho','xi_rho')
def nc(fn,**x):
    d=Dataset(f'{out}/{fn}','w',format='NETCDF3_64BIT_OFFSET')
    for k,v in dict(xi_rho=L+2,eta_rho=M+2,xi_u=L+1,eta_v=M+1,s_rho=N,**x).items(): d.createDimension(k,v)
    return d
def put(d,n,dims,a,**at):
    v=d.createVariable(n,'f8',dims); v[...]=a
    for k,x in at.items(): setattr(v,k,x)
d=nc('grd.nc'); q=d.createVariable('spherical','S1',()); q[...]=b'T'
for k in V: put(d,k,R,g[k])
put(d,'hraw',R,h); put(d,'xl',(),(1/g['pm'][0]).sum()); put(d,'el',(),(1/g['pn'][:,0]).sum()); d.close()
# parent patch and streamfunction solver
P=Dataset(GRD); plon=(np.array(P['lon_rho'][:])+180)%360-180; plat=np.array(P['lat_rho'][:]); la0=lat.mean(); lo0=lon.mean(); KY=111.2e3; KX=KY*np.cos(np.radians(la0))
X,Y=(plon-lo0)*KX,(plat-la0)*KY; x,y=(lon-lo0)*KX,(lat-la0)*KY; b=(X>x.min()-3e4)&(X<x.max()+3e4)&(Y>y.min()-3e4)&(Y<y.max()+3e4); jj,ii=np.where(b); s=np.s_[jj.min():jj.max()+1,ii.min():ii.max()+1]; X,Y=X[s],Y[s]
mp=np.array(P['mask_rho'][s])>0; pm,pn=np.array(P['pm'][s]),np.array(P['pn'][s]); ny,nx=mp.shape; n=ny*nx; I_=np.arange(n).reshape(ny,nx)
J,I=np.mgrid[:ny,:nx]; idx=LinearNDInterpolator(np.c_[X.ravel(),Y.ravel()],np.c_[J.ravel(),I.ravel()].astype(float))(np.c_[x.ravel(),y.ravel()]).T; assert np.isfinite(idx).all()
near=tuple(distance_transform_edt(~mp,return_distances=False,return_indices=True)); C=lambda a,o=1: map_coordinates(np.asarray(a,float)[near],idx,order=o,mode='nearest').reshape(h.shape)
mv,mu=mp[:,1:]&mp[:,:-1],mp[1:]&mp[:-1]
def D(a,b_,w): k=np.arange(a.size); return coo_matrix((np.r_[-w,w],(np.r_[k,k],np.r_[a,b_])),(a.size,n)).tocsr()
OP=vstack([D(I_[:,:-1][mv],I_[:,1:][mv],.5*(pm[:,1:]+pm[:,:-1])[mv]),-D(I_[:-1][mu],I_[1:][mu],.5*(pn[1:]+pn[:-1])[mu])]).tocsr()*2000; LU=splu((OP.T@OP+1e-7*identity(n)).tocsc())
r=Dataset(RND); H=550.; r0=1027.4; gr=9.81; at,bt=.8e-4,.0425e-4; rT=lambda T:-r0*(at*T+bt*T*T); Ti=lambda q:(-at+np.sqrt(np.maximum(at**2-4*bt*q/r0,1e-12)))/(2*bt); f=g['f']; f0=f.mean()
ts,tb,hc=5.,2.,300.
def cs(s): c=(1-np.cosh(ts*s))/(np.cosh(ts)-1); return (np.exp(tb*c)-1)/(1-np.exp(-tb))
sr=(np.arange(1,N+1)-N-.5)/N; sw=(np.arange(N+1)-N)/N; e=lambda a,k:a.reshape((-1,)+(1,)*k)
zz=lambda hh,s:hh*(hc*e(s,hh.ndim)+hh*e(cs(s),hh.ndim))/(hc+hh)
import gsw
def settle(T,S):   # keep the real surface; deepen the mixed layer wherever water below would be lighter
    for k in range(T.shape[0]-2,-1,-1):
        b=gsw.sigma0(S[k],T[k])<gsw.sigma0(S[k+1],T[k+1])+2e-4; T[k]=np.where(b,T[k+1],T[k]); S[k]=np.where(b,S[k+1],S[k])
    return T,S
def level(p,hh,ff,T,S,mm):   # sea level that gives the intended bottom pressure with this density
    z=zz(hh,sr); w=np.diff(zz(hh,sw),axis=0); F=np.exp(z/H); st=((gsw.rho_t_exact(np.maximum(S,0),T,-z)-gsw.rho_t_exact(35+1.2*F,5+17*F,-z))*w).sum(0)/r0
    return (ff*p*np.exp(-hh/H)/gr-st)*mm
def surf(k):
    u,v=np.ma.filled(r['u_surf'][k],0),np.ma.filled(r['v_surf'][k],0); ur=np.pad(.5*(u[:,1:]+u[:,:-1]),((0,0),(1,1)),'edge')[s]; vr=np.pad(.5*(v[1:]+v[:-1]),((1,1),(0,0)),'edge')[s]
    rhs=np.r_[(.5*(vr[:,1:]+vr[:,:-1]))[mv],(.5*(ur[1:]+ur[:-1]))[mu]]*2000; ps=LU.solve(OP.T@rhs).reshape(ny,nx); ps-=ps[mp].mean(); mis=np.sqrt(np.mean((OP@ps.ravel()-rhs)**2)/np.mean(rhs**2))
    p=C(ps,1); py,px=np.gradient(p,axis=0)*g['pn'],np.gradient(p,axis=1)*g['pm']; return dict(p=p,u=-py,v=px,T=C(np.array(r['t_surf'][k][s])),S=C(np.array(r['s_surf'][k][s]))),mis
def prof(a,hh,mm,what,ss=None,ff=0):   # 3-D values on the points given
    z=zz(hh,sr); F=np.exp(z/H)
    if what in'uv': o=a*F*mm; w=np.diff(zz(hh,sw),axis=0); return o,(o*w).sum(0)/w.sum(0)
    w=np.exp(-(z/40.)**2)
    if what=='S': S=35+1.2*F; return (S+(ss-S)*w)*mm
    T=Ti(rT(5+17*F)-(r0*ff/gr)*a*F/H); return (T+(ss-T)*w)*mm
tr=np.array(r['ocean_time'][:]); W=lambda a,ax:.5*(np.take(a,range(1,a.shape[ax]),ax)+np.take(a,range(a.shape[ax]-1),ax)); mU,mVv=m[:,1:]*m[:,:-1],m[1:]*m[:-1]
B={}; sl=dict(west=(slice(None),0),east=(slice(None),-1),south=(0,slice(None)),north=(-1,slice(None)))
for k in range(24):
    a,mis=surf(k); us,vs=W(a['u'],1),W(a['v'],0); hu,hv=W(h,1),W(h,0)
    if k==0:
        d=nc('ini.nc',time=None); put(d,'ocean_time',('time',),[tr[0]],units='second'); q0,q1=settle(prof(a['p'],h,m,'T',a['T'],f),prof(a['p'],h,m,'S',a['S'])); T0_=prof(a['p'],h,m,'T',a['T'],f); zr=zz(h,sr); print('columns changed below 150 m',((abs(q0-T0_)>.05)&(zr<-150)&(m>0)).any(0).sum()/m.sum(),'coldest before',T0_[:,m>0].min()); z2=level(a['p'],h,f,q0,q1,m)
        put(d,'zeta',('time',)+R,z2[None]); q,qb=prof(us,hu,mU,'u'); put(d,'u',('time','s_rho','eta_rho','xi_u'),q[None]); put(d,'ubar',('time','eta_rho','xi_u'),qb[None]); print('umax',abs(q).max(),end=' ')
        q,qb=prof(vs,hv,mVv,'v'); put(d,'v',('time','s_rho','eta_v','xi_rho'),q[None]); put(d,'vbar',('time','eta_v','xi_rho'),qb[None]); print('vmax',abs(q).max(),'zeta',z2.min(),z2.max())
        q,qs=(q0,q1); print('T',q[:,m>0].min(),q.max()); put(d,'temp',('time','s_rho')+R,q[None]); q=qs; put(d,'salt',('time','s_rho')+R,q[None]); d.theta_s,d.theta_b,d.hc=ts,tb,hc; d.close(); del q
    for n_,x in sl.items():
        u3,ub=prof(us[x],hu[x],mU[x],'u'); v3,vb=prof(vs[x],hv[x],mVv[x],'v')
        t_,s3=settle(prof(a['p'][x],h[x],m[x],'T',a['T'][x],f[x]),prof(a['p'][x],h[x],m[x],'S',a['S'][x]))
        for key,val in dict(zeta=level(a['p'][x],h[x],f[x],t_,s3,m[x]),ubar=ub,vbar=vb,u=u3,v=v3,temp=t_,salt=s3).items(): B.setdefault(key+'_'+n_,[]).append(val)
print('surface-flow misfit',round(float(mis),2))
d=nc('bry.nc',bry_time=25); put(d,'bry_time',('bry_time',),np.r_[tr,tr[-1]+30*86400]/86400,units='days')
for k,v in B.items():
    c,side=k.split('_'); ax={'u':'xi_u','v':'eta_v'}.get(c[0]); along='eta' if side in('west','east') else 'xi'; dm=('xi_u' if c[0]=='u' else 'xi_rho') if along=='xi' else ('eta_v' if c[0]=='v' else 'eta_rho')
    put(d,k,('bry_time',)+(('s_rho',) if v[0].ndim==2 else ())+(dm,),np.array(v+[v[-1]]))
d.close()
d=nc('frc.nc',time=2,rad_time=2)
for t in('time','rad_time'): put(d,t,(t,),[tr[0]/86400-1,tr[0]/86400+30],units='days')
c,s_=np.cos(g['angle']),np.sin(g['angle']); ue,vn=4.,4.   # wind from the southwest, 5.7 m/s
for k,t,val,un in(('uwnd','time',ue*c+vn*s_,'m/s'),('vwnd','time',-ue*s_+vn*c,'m/s'),('Tair','time',21.,'Celsius'),('qair','time',.011,'kg/kg'),('rain','rad_time',0.,'cm/day'),('lwrad','rad_time',370.,'W/m^2'),('swrad','rad_time',220.,'W/m^2')): put(d,k,(t,)+R,val+0*h[None],units=un)
d.close(); w=m>0; print(out,h.shape,'wet',w.mean().round(3),'h',h[w].min(),h.max(),'2-D limit s',(1/np.sqrt(9.81*h*(g['pm']**2+g['pn']**2)))[w].min())
