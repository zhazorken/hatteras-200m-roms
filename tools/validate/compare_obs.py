#!/usr/bin/env python3
"""Compare model output with observations.
 python compare_obs.py points GRID.nc OBS.csv OUT.csv --var temp his*.nc     gliders, moorings, CTD, ADCP
 python compare_obs.py map    GRID.nc SAT.nc OUT.nc --var temp --satvar analysed_sst his*.nc    satellite SST or sea level
OBS.csv columns: time (UTC, ISO), lon, lat, depth (m, positive down), value; optional: name.
--var: temp salt zeta u_east v_north. Model files: joined ROMS his or avg files (time in s since 2000-01-01).
Points: linear in space and depth; model time interpolated linearly. Points outside the grid, on land, below the bottom, or outside the
model period are dropped and counted. --rim cells next to the edges are excluded (default 12).
Maps: the satellite field is interpolated to the model grid at the nearest record within --hours (default 12);
the model is first smoothed to the satellite's resolution (--km, half-width of the smoothing).
Sea level: --anomaly removes the mean difference (model and satellite use different zero levels). Kelvin becomes Celsius."""
import argparse,csv,sys,numpy as np
from datetime import datetime,timezone
from netCDF4 import Dataset,num2date
from scipy.interpolate import LinearNDInterpolator,RegularGridInterpolator
from scipy.ndimage import map_coordinates,gaussian_filter
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
a('what',choices=['points','map']); a('grid'); a('obs'); a('out'); a('files',nargs='+'); a('--var',default='temp'); a('--satvar'); a('--theta',default='5,2,300'); a('--rim',type=int,default=12); a('--hours',type=float,default=12.); a('--km',type=float,default=0.); a('--anomaly',action='store_true')
E=datetime(2000,1,1,tzinfo=timezone.utc)
def stats(m,o):
    d=m-o; r=np.corrcoef(m,o)[0,1] if len(m)>2 and m.std()>0 and o.std()>0 else np.nan; return dict(n=len(m),bias=d.mean(),rmse=np.sqrt((d**2).mean()),centered_rmse=d.std(),r=r,model_std=m.std(),obs_std=o.std())
def main():
    o=p.parse_args(); g=Dataset(o.grid); lo=(np.asarray(g['lon_rho'][:],float)+180)%360-180; la=np.asarray(g['lat_rho'][:],float); h=np.asarray(g['h'][:],float); m=np.asarray(g['mask_rho'][:])>0; an=np.asarray(g['angle'][:],float); ny,nx=h.shape; k=np.cos(np.radians(la.mean())); ts,tb,hc=map(float,o.theta.split(','))
    R=[(f,i,float(t)) for f in sorted(o.files) for i,t in enumerate(Dataset(f)['ocean_time'][:])]; R=sorted({r[2]:r for r in R}.values(),key=lambda r:r[2]); T=np.array([r[2] for r in R]); C={}
    def field(i,v):
        if (i,v) not in C:
            if len(C)>12: C.pop(next(iter(C)))
            d=Dataset(R[i][0]); F=lambda n:np.ma.filled(d[n][R[i][1]],0).astype(float)
            if v in('u_east','v_north'):
                u=F('u'); w=F('v'); ur=np.zeros((u.shape[0],ny,nx)); vr=ur.copy(); ur[:,:,1:-1]=.5*(u[:,:,1:]+u[:,:,:-1]); vr[:,1:-1]=.5*(w[:,1:]+w[:,:-1]); C[i,v]=ur*np.cos(an)-vr*np.sin(an) if v=='u_east' else ur*np.sin(an)+vr*np.cos(an)
            else: C[i,v]=F(v)
        return C[i,v]
    if o.what=='points':
        J,I=np.mgrid[:ny,:nx]; ix=LinearNDInterpolator(np.c_[lo.ravel()*k,la.ravel()],np.c_[J.ravel(),I.ravel()].astype(float)); rows=list(csv.DictReader(open(o.obs))); P=ix(np.array([[((float(r['lon'])+180)%360-180)*k,float(r['lat'])] for r in rows])); drop=dict(outside=0,land=0,time=0,depth=0); K=[]
        for r,(j,i) in zip(rows,P):
            t=datetime.fromisoformat(r['time'].replace('Z','+00:00')); t=(t if t.tzinfo else t.replace(tzinfo=timezone.utc)); t=(t-E).total_seconds(); q=int(np.searchsorted(T,t))
            if not np.isfinite(j) or min(i,j,nx-1-i,ny-1-j)<o.rim: drop['outside']+=1; continue
            j0,i0=int(j),int(i); c=np.s_[j0:j0+2,i0:i0+2]; W=np.outer([1-(j-j0),j-j0],[1-(i-i0),i-i0])*m[c]
            if W.sum()<.5: drop['land']+=1; continue
            if t<T[0] or t>T[-1]: drop['time']+=1; continue
            W/=W.sum(); b=min(max(q,1),len(T)-1); w=(t-T[b-1])/(T[b]-T[b-1]) if len(T)>1 else 0; H=(h[c]*W).sum(); z=-float(r.get('depth') or 0)
            def col(n):
                F=field(n,o.var)
                if F.ndim==2: return (F[c]*W).sum()
                N=F.shape[0]; s=(np.arange(1,N+1)-N-.5)/N; cs=(np.exp(tb*(1-np.cosh(ts*s))/(np.cosh(ts)-1))-1)/(1-np.exp(-tb)); ze=(field(n,'zeta')[c]*W).sum(); zr=ze+(ze+H)*(hc*s+H*cs)/(hc+H); return np.interp(z,zr,(F[:,c[0],c[1]]*W).sum((1,2)))
            if -z>H: drop['depth']+=1; continue
            K.append((r['time'],r['lon'],r['lat'],-z,float(r['value']),(1-w)*col(b-1)+w*col(b) if len(T)>1 else col(0),r.get('name','')))
        if not K: sys.exit(f'no usable points; dropped {drop}')
        M,O=np.array([x[5] for x in K]),np.array([x[4] for x in K]); 
        if o.anomaly: M=M-(M-O).mean()
        with open(o.out,'w',newline='') as f: w=csv.writer(f); w.writerow('time lon lat depth obs model name'.split()); w.writerows([(*x[:5],round(float(q),5),x[6]) for x,q in zip(K,M)])
        print('dropped',drop); print({k_:(round(float(v),4) if k_!='n' else v) for k_,v in stats(M,O).items()})
        for n in sorted({x[6] for x in K}-{''}): s=np.array([x[6]==n for x in K]); print(' ',n,{k_:(round(float(v),4) if k_!='n' else v) for k_,v in stats(M[s],O[s]).items()})
    else:
        S=Dataset(o.obs); v=S[o.satvar]; nm={x.lower():x for x in S.variables}; y,x=[np.asarray(S[next(nm[c] for c in q if c in nm)][:],float) for q in(('lat','latitude'),('lon','longitude'))]; x=(x+180)%360-180; oy,ox=np.argsort(y),np.argsort(x); st=[(d.replace(tzinfo=timezone.utc) if d.tzinfo is None else d) for d in num2date(S['time'][:],S['time'].units,only_use_cftime_datetimes=False,only_use_python_datetimes=True)]; dx=1/float(np.mean(g['pm'][:]))
        sel=(slice(None),slice(None)); D=Dataset(o.out,'w'); D.createDimension('time',None); D.createDimension('eta_rho',ny); D.createDimension('xi_rho',nx); V={n:D.createVariable(n,'f4',('time','eta_rho','xi_rho'),fill_value=np.nan) for n in('model','satellite')}; tv=D.createVariable('time','f8',('time',)); tv.units='days since 2000-01-01'; ok=m.copy(); r_=o.rim; ok[:r_]=ok[-r_:]=False; ok[:,:r_]=ok[:,-r_:]=False; n=0; A=[]
        for q,t in enumerate(st):
            t=(t-E).total_seconds(); i=int(np.argmin(abs(T-t)))
            if abs(T[i]-t)>o.hours*3600: continue
            f=np.ma.filled(v[q].astype(float),np.nan)[oy][:,ox]; f=f-273.15 if np.nanmedian(f)>200 else f; s=RegularGridInterpolator((y[oy],x[ox]),f,bounds_error=False,fill_value=np.nan)(np.stack([la,lo],-1)); F=field(i,o.var); F=F if F.ndim==2 else F[-1]
            if o.km>0: w=gaussian_filter(m.astype(float),o.km*1e3/dx); F=gaussian_filter(np.where(m,F,0),o.km*1e3/dx)/np.maximum(w,1e-6)
            c=ok&np.isfinite(s)
            if not c.any(): continue
            if o.anomaly: F=F-(F-s)[c].mean()
            V['model'][n]=np.where(ok,F,np.nan); V['satellite'][n]=np.where(ok,s,np.nan); tv[n]=t/86400; n+=1; z=stats(F[c],s[c]); A.append(z); print(st[q].isoformat()[:16],{k_:(round(float(v_),4) if k_!='n' else v_) for k_,v_ in z.items()})
        D.close(); print('matched',n,'of',len(st),'satellite records') if n else sys.exit('no satellite record within the model period')
if __name__=='__main__': main()
