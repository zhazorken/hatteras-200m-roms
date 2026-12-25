#!/usr/bin/env python3
"""Production nest grids: 600 m (your hatteras_grd.nc points) and 200 m (box read off the proposal figure),
plus the extraction file telling each parent run where to save child boundary data.
  python make_grids.py PARENT_2KM.nc HATTERAS_600m.nc [SRTM15_V2.7.nc]
Without SRTM15 the depths are interpolated from the 2 km grid (PROVISIONAL: no detail below ~4 km)."""
import os, sys, numpy as np
from netCDF4 import Dataset
from scipy.interpolate import LinearNDInterpolator, RegularGridInterpolator
from scipy.ndimage import map_coordinates, distance_transform_edt, gaussian_filter, label
PAR,HAT=sys.argv[1:3]; SRTM=sys.argv[3] if len(sys.argv)>3 else None
R=6371e3; RX=0.2; HMIN=float(os.environ.get('HMIN') or 8); RIM=30          # rim: cells over which depths blend to the parent
w180=lambda a:(a+180)%360-180
def place(L,M,dx,lon0,lat0,ang):
    """Mercator about a rotated equator through (lon0,lat0); returns lon,lat,pm,pn,angle at rho points"""
    x=(np.arange(L+2)-(L+1)/2)*dx/R; y=(np.arange(M+2)-(M+1)/2)*dx/R; X,Y=np.meshgrid(x,y)
    def ll(X,Y):
        a=np.radians(ang); X,Y=X*np.cos(a)-Y*np.sin(a),X*np.sin(a)+Y*np.cos(a); p=2*np.arctan(np.exp(Y))-np.pi/2
        v=np.array([np.cos(p)*np.cos(X),np.cos(p)*np.sin(X),np.sin(p)]); t,l=np.radians(lat0),np.radians(lon0)
        v=np.array([np.cos(t)*v[0]-np.sin(t)*v[2],v[1],np.sin(t)*v[0]+np.cos(t)*v[2]])
        return np.degrees(np.arctan2(v[1],v[0])+l),np.degrees(np.arcsin(v[2]))
    d=dx/R/2; lo,la=ll(X,Y); a1,b1=ll(X-d,Y); a2,b2=ll(X+d,Y); a3,b3=ll(X,Y-d); a4,b4=ll(X,Y+d)
    c=np.cos(np.radians(la)); q=np.radians; s1=R*np.hypot(q(a2-a1)*c,q(b2-b1)); s2=R*np.hypot(q(a4-a3)*c,q(b4-b3))
    return lo,la,1/s1,1/s2,np.arctan2(q(b2-b1),q(a2-a1)*c)
def index_in(P,lo,la):
    k=np.cos(np.radians(35)); X,Y=P['lon']*k,P['lat']; m=(X>lo.min()*k-.2)&(X<lo.max()*k+.2)&(Y>la.min()-.2)&(Y<la.max()+.2)
    J,I=np.where(m); return LinearNDInterpolator(np.c_[X[m],Y[m]],np.c_[J,I].astype(float))(np.c_[lo.ravel()*k,la.ravel()]).T.reshape((2,)+lo.shape)
def read(fn):
    d=Dataset(fn); g=lambda n:np.array(d[n][:],float); return dict(lon=w180(g('lon_rho')),lat=g('lat_rho'),h=g('h'),mask=g('mask_rho'),pm=g('pm'),pn=g('pn'),angle=g('angle'))
def rx0(h,m): return max((np.abs(np.diff(h,axis=a))/(h.take(range(1,h.shape[a]),a)+h.take(range(h.shape[a]-1),a))*m.take(range(1,h.shape[a]),a)*m.take(range(h.shape[a]-1),a)).max() for a in(0,1))
def smooth(h):
    q=(1-RX)/(1+RX)                         # raise shallow side until h_shallow/h_deep >= q (Martinho & Batteen 2006)
    for n in range(4000):
        o=h.copy()
        h[:,1:]=np.maximum(h[:,1:],q*h[:,:-1]); h[:,:-1]=np.maximum(h[:,:-1],q*h[:,1:]); h[1:]=np.maximum(h[1:],q*h[:-1]); h[:-1]=np.maximum(h[:-1],q*h[1:])
        if np.abs(h-o).max()<1e-6: break
    return h
def finish(C,P):
    idx=index_in(P,C['lon'],C['lat']); assert np.isfinite(idx).all(),'child leaves the parent domain'
    k=distance_transform_edt(P['mask']<.5,return_distances=False,return_indices=True)
    hp=map_coordinates(P['h'][tuple(k)],idx,order=1); mp=(map_coordinates(P['mask'],idx,order=1)>.5)
    if SRTM:
        s=Dataset(SRTM); nm=[n for n in('z','elevation','topo') if n in s.variables][0]; x=s['lon'][:].data; y=s['lat'][:].data
        i=np.where((x>C['lon'].min()-.1)&(x<C['lon'].max()+.1))[0]; j=np.where((y>C['lat'].min()-.1)&(y<C['lat'].max()+.1))[0]
        z=-np.array(s[nm][j[0]:j[-1]+1,i[0]:i[-1]+1],float); z=RegularGridInterpolator((y[j],x[i]),z)(np.c_[C['lat'].ravel(),C['lon'].ravel()]).reshape(hp.shape)
        m=z>0; h=np.exp(gaussian_filter(np.log(np.maximum(z,HMIN)),1.5))
    else: h,m=hp.copy(),mp.copy()
    n1,n2=h.shape; J,I=np.mgrid[:n1,:n2]; e=np.minimum.reduce([J,I,n1-1-J,n2-1-I]); a=np.clip(e/RIM,0,1); a=.5-.5*np.cos(np.pi*a)
    h=smooth(np.maximum(a*h+(1-a)*hp,HMIN)); m=np.where(e<3,mp,m)          # depths and mask match the parent at the rim
    if SRTM: m&=distance_transform_edt(~mp)/np.sqrt(C['pm']*C['pn']).mean()<4000.   # no water more than 4 km from the parent's water (sounds the parent treats as land)
    for _ in range(50):                      # fill dead ends and one-cell channels inside the rim
        p=np.pad(m,1,mode='edge'); x=p[1:-1,:-2].astype(int)+p[1:-1,2:]; y=p[:-2,1:-1].astype(int)+p[2:,1:-1]; b=m&((x==0)|(y==0))&(e>=3)
        if not b.any(): break
        m=m&~b
    lb,n=label(m); m=lb==np.argmax(np.bincount(lb[m]));                      # drop isolated ponds
    C.update(h=h,mask=m.astype(float),hraw=hp); return C
def write(fn,C,src):
    n1,n2=C['h'].shape; d=Dataset(fn,'w',format='NETCDF3_64BIT_OFFSET')
    for k,v in dict(xi_rho=n2,eta_rho=n1,xi_u=n2-1,eta_v=n1-1).items(): d.createDimension(k,v)
    q=d.createVariable('spherical','S1',()); q[...]=b'T'
    C['f']=2*7.2921e-5*np.sin(np.radians(C['lat']))
    for k,n in dict(h='h',hraw='hraw',f='f',pm='pm',pn='pn',lon_rho='lon',lat_rho='lat',angle='angle',mask_rho='mask').items(): v=d.createVariable(k,'f8',('eta_rho','xi_rho')); v[:]=C[n]
    d.bathymetry_source=src; d.close(); w=C['mask']>0; dx=1/max(C['pm'].max(),C['pn'].max())
    print(f"{fn}: {n2-2}x{n1-2} dx {dx:.1f} m h {C['h'][w].min():.0f}-{C['h'][w].max():.0f} wet {w.mean():.2f} <100 m {(C['h'][w]<100).mean():.2f} rx0 {rx0(C['h'],C['mask']):.3f} 2-D dt limit {.89*dx/np.sqrt(2*9.81*C['h'][w].max()):.2f} s",flush=True)
def edata(fn,C,P,gname,period):
    d=Dataset(fn,'w'); d.createDimension('two',2); d.createDimension('three',3); av=lambda a,x:.5*(a.take(range(1,a.shape[x]),x)+a.take(range(a.shape[x]-1),x))
    G={'r':(C['lon'],C['lat'],C['angle'],C['mask']),'u':[av(C[n],1) for n in('lon','lat','angle')]+[C['mask'][:,1:]*C['mask'][:,:-1]],'v':[av(C[n],0) for n in('lon','lat','angle')]+[C['mask'][1:]*C['mask'][:-1]]}
    out={}
    for side,s in dict(west=np.s_[:,0],east=np.s_[:,-1],south=np.s_[0,:],north=np.s_[-1,:]).items():
        if G['r'][3][s].sum()==0: print('  ',side,'is all land: closed'); continue
        for t,(lo,la,an,mk) in G.items():
            j,i=index_in(P,lo[s],la[s]); assert np.isfinite(i[mk[s]>0]).all(); i=np.where(np.isfinite(i),i-.5,-1e5); j=np.where(np.isfinite(j),j-.5,-1e5)
            dn=gname+('_eta_' if side in('west','east') else '_xi_')+('v' if t=='v' and side in('west','east') else 'u' if t=='u' and side in('south','north') else 'rho')
            if dn not in d.dimensions: d.createDimension(dn,i.size)
            v=d.createVariable(f'{gname}_{side}_{t}','f4',('two' if t=='r' else 'three',dn)); v[:]=np.array([i,j] if t=='r' else [i,j,an[s]])
            v.output_vars={'r':'zeta, temp, salt','u':'ubar, u','v':'vbar, v'}[t]; v.output_period=float(period)
        out[side]=float(G['r'][3][s].mean())
    d.close(); print('  ',fn,'wet fraction of open sides',{k:round(v,2) for k,v in out.items()})
P2=read(PAR); src='SRTM15+ V2.7' if SRTM else 'PROVISIONAL: interpolated from the 2 km grid'
C6=read(HAT); C6=finish(C6,P2); write('nc600_grd.nc',C6,src); edata('edata_2km_to_600m.nc',C6,P2,'grid600',1800)
# 358 x 461 km, tilted 42.5 degrees: the shelf from Cape Fear to 36.8 N, with the Gulf Stream crossing the two ends rather than running along the offshore side or out of a corner.
lo,la,pm,pn,an=place(1792,2304,200.,-75.336,34.215,-42.5); C2=finish(dict(lon=lo,lat=la,pm=pm,pn=pn,angle=an),C6); write('nc200_grd.nc',C2,src); edata('edata_600m_to_200m.nc',C2,C6,'grid200',1800)
print('200 m corners',[(round(float(lo[c]),2),round(float(la[c]),2)) for c in((0,0),(0,-1),(-1,-1),(-1,0))])
# mid-size 200 m grid (102 x 102 km over the Hatteras shelf break): a first real run that fits one node
lo,la,pm,pn,an=place(512,512,200.,-75.20,35.00,-27.); CM=finish(dict(lon=lo,lat=la,pm=pm,pn=pn,angle=an),C6); write('mid200_grd.nc',CM,src); edata('edata_600m_to_mid200.nc',CM,C6,'mid200',1800)
