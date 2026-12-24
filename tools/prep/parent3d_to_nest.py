#!/usr/bin/env python3
"""Initial + boundary files for a UCLA-ROMS nest from REAL 3-D parent output (his/avg).
python parent3d_to_nest.py PARENT_GRD.nc CHILD_GRD.nc N theta_s theta_b hc OUTPREFIX parent_avg*.nc
Horizontal: linear (land filled from nearest water). Vertical: linear in z. Velocity rotated between grids.
First record -> OUTPREFIX_ini.nc ; all records -> OUTPREFIX_bry.nc
--start DAY (days since 2000) skips earlier records, so the nest can start mid-file.
N theta_s theta_b hc are the CHILD's; the parent's are read from its files.
Parent files may be cropped: optional global attributes j0,i0 give the crop's corner (0-based rho index)."""
import sys,numpy as np
from netCDF4 import Dataset
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import map_coordinates,distance_transform_edt
def cs(N,ts,tb,w=False):
    s=((np.arange(N+1)-N)/N) if w else ((np.arange(1,N+1)-N-.5)/N); c=(1-np.cosh(ts*s))/(np.cosh(ts)-1); return s,(np.exp(tb*c)-1)/(1-np.exp(-tb))
def zz(h,z0,N,ts,tb,hc,w=False):
    s,c=cs(N,ts,tb,w); q=(hc*s[:,None,None]+h*c[:,None,None])/(hc+h); return z0+(z0+h)*q
def main():
    st=None; only='--ini-only' in sys.argv
    if only: sys.argv.remove('--ini-only')
    if '--start' in sys.argv: k=sys.argv.index('--start'); st=float(sys.argv[k+1]); del sys.argv[k:k+2]
    PG,CG,N,ts,tb,hc,out=sys.argv[1:8]; N=int(N); ts,tb,hc=map(float,(ts,tb,hc)); files=sorted(sys.argv[8:])
    d0=Dataset(files[0]); j0=int(getattr(d0,'j0',0)); i0=int(getattr(d0,'i0',0)); ny,nx=d0['temp'].shape[-2:]; NP=d0['temp'].shape[-3]
    miss=[a for a in('theta_s','theta_b','hc') if not hasattr(d0,a)]
    if miss: raise SystemExit(f'{files[0]} lacks {miss}: the parent levels are unknown. The 2 km run of May 2018 used 6, 6, 250.')
    pts,ptb,phc=[float(getattr(d0,a)) for a in('theta_s','theta_b','hc')]; print(f'parent levels: N={NP} theta_s={pts} theta_b={ptb} hc={phc}')
    s=np.s_[j0:j0+ny,i0:i0+nx]; g=Dataset(PG); lon=np.array(g['lon_rho'][s],float); lon=(lon+180)%360-180; lat=np.array(g['lat_rho'][s],float); hp=np.array(g['h'][s],float); mp=np.array(g['mask_rho'][s])>0; ap=np.array(g['angle'][s],float)
    c=Dataset(CG); lo=np.array(c['lon_rho'][:],float); lo=(lo+180)%360-180; la=np.array(c['lat_rho'][:],float); h=np.array(c['h'][:]); m=np.array(c['mask_rho'][:]); ac=np.array(c['angle'][:])
    k=np.cos(np.radians(la.mean())); J,I=np.mgrid[:ny,:nx]; ix=LinearNDInterpolator(np.c_[lon.ravel()*k,lat.ravel()],np.c_[J.ravel(),I.ravel()].astype(float))(np.c_[lo.ravel()*k,la.ravel()]).T
    assert np.isfinite(ix).all(),'parent file does not cover the nest'
    nn=tuple(distance_transform_edt(~mp,return_distances=False,return_indices=True)); H=lambda a:map_coordinates(np.asarray(a,float)[nn],ix,order=1,mode='nearest').reshape(h.shape)
    hpc=H(hp); da=H(ap)-ac; ca,sa=np.cos(da),np.sin(da)
    def vert(F,zp,zc):                        # columns: parent levels -> child levels, constant beyond the ends
        o=np.empty_like(zc); 
        for q in range(zc.shape[0]):
            i=np.clip((zp<zc[q]).sum(0),1,zp.shape[0]-1); a=np.take_along_axis(zp,i[None]-1,0)[0]; b=np.take_along_axis(zp,i[None],0)[0]; w=np.clip((zc[q]-a)/(b-a),0,1)
            o[q]=(1-w)*np.take_along_axis(F,i[None]-1,0)[0]+w*np.take_along_axis(F,i[None],0)[0]
        return o
    av=lambda a,x:.5*(np.take(a,range(1,a.shape[x]),x)+np.take(a,range(a.shape[x]-1),x)); mu=m[:,1:]*m[:,:-1]; mv=m[1:]*m[:-1]
    recs=[]; T=[]; X=[q for q in('gsdye','shelfdye') if q in d0.variables]   # dyes are passed on when the parent has them
    EDGE=dict(west=(slice(None),0),east=(slice(None),-1),south=(0,slice(None)),north=(-1,slice(None)))
    M,L=h.shape; R=('eta_rho','xi_rho'); D=dict(zeta=R,ubar=('eta_rho','xi_u'),vbar=('eta_v','xi_rho'),u=('s_rho','eta_rho','xi_u'),v=('s_rho','eta_v','xi_rho'),temp=('s_rho',)+R,salt=('s_rho',)+R,**{q:('s_rho',)+R for q in X})
    def new(fn,**x):
        d=Dataset(fn,'w',format='NETCDF3_64BIT_OFFSET')
        for a,b in dict(xi_rho=L,eta_rho=M,xi_u=L-1,eta_v=M-1,s_rho=N,**x).items(): d.createDimension(a,b)
        return d
    def write_ini(rec,t0):
        d=new(out+'_ini.nc',time=None); q=d.createVariable('ocean_time','f8',('time',)); q.units='second'; q[0]=t0
        for n in D: q=d.createVariable(n,'f8',('time',)+D[n]); q[0]=rec[n]
        d.theta_s,d.theta_b,d.hc=ts,tb,hc; d.close()
    for f in files:
        d=Dataset(f)
        for r in range(d['temp'].shape[0]):
            if st is not None and float(d['ocean_time'][r])/86400<st-1e-6: continue
            z0=H(d['zeta'][r]); zp=zz(hpc,z0,NP,pts,ptb,phc); zc=zz(h,z0,N,ts,tb,hc); Hz=np.diff(zz(h,z0,N,ts,tb,hc,True),axis=0)
            u=np.asarray(d['u'][r],float); v=np.asarray(d['v'][r],float); ur=np.zeros((NP,ny,nx)); vr=np.zeros((NP,ny,nx))
            # cropped files hold u at xi i0..i0+nx-2 and v at eta j0..j0+ny-2; the outer line is copied inward
            ur[:,:,1:-1]=av(u,2); ur[:,:,0]=u[:,:,0]; ur[:,:,-1]=u[:,:,-1]; vr[:,1:-1]=av(v,1); vr[:,0]=v[:,0]; vr[:,-1]=v[:,-1]
            P=lambda A:vert(np.array([H(a) for a in A]),zp,zc); U,V=P(ur),P(vr); U,V=U*ca-V*sa,U*sa+V*ca
            uu,vv=av(U,2)*mu,av(V,1)*mv; hu,hv=av(Hz,2),av(Hz,1)
            rec=dict(zeta=z0*m,u=uu,v=vv,ubar=(uu*hu).sum(0)/hu.sum(0),vbar=(vv*hv).sum(0)/hv.sum(0),temp=P(np.asarray(d['temp'][r],float))*m,salt=P(np.asarray(d['salt'][r],float))*m,**{q:P(np.asarray(d[q][r],float))*m for q in X})
            lo_=rec['salt']<0; n0=int(lo_.sum())
            if n0:                                # the 2 km run dips below zero in a few shallow, nearly fresh cells inside Chesapeake Bay
                f0=n0/max(m.sum()*N,1); print('salinity below 0 set to 0.01: %d of %d wet cells, lowest %.2f'%(n0,m.sum()*N,rec['salt'].min()))
                if f0>1e-3 or rec['salt'].min()<-3: raise SystemExit('too many or too low to be overshoot: check the parent file')
                rec['salt'][lo_]=.01
            if not recs: write_ini(rec,float(d['ocean_time'][r]))
            if only: print('start file only'); return
            recs.append({f'{n_}_{e}':a[(slice(None),)*(a.ndim-2)+x].copy() for n_,a in rec.items() for e,x in EDGE.items()}); T.append(float(d['ocean_time'][r])); print(f.split('/')[-1],r,'day %.3f'%(T[-1]/86400),'max speed %.2f'%abs(uu).max(),flush=True)
    d=new(out+'_bry.nc',bry_time=len(T)); d.theta_s,d.theta_b,d.hc=ts,tb,hc; q=d.createVariable('bry_time','f8',('bry_time',)); q.units='days'; q[:]=np.array(T)/86400
    for side,x in dict(west=(slice(None),0),east=(slice(None),-1),south=(0,slice(None)),north=(-1,slice(None))).items():
        for n in D:
            z=('s_rho',) if len(D[n])==3 else (); q=d.createVariable(f'{n}_{side}','f8',('bry_time',)+z+(D[n][-2 if side in('west','east') else -1],)); q[:]=np.array([r[f'{n}_{side}'] for r in recs])
    d.close()
if __name__=='__main__': main()
