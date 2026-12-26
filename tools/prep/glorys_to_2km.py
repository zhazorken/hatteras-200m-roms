#!/usr/bin/env python3
"""Start and edge files for the 2 km run from GLORYS daily means, with the tide of the 6 km run added at the edges.
  python glorys_to_2km.py GRID_2KM.nc OUTDIR 2018-04-22 2018-06-24 --glorys 'glorys_*.nc' --tide-from bry1.nc bry2.nc ... [--levels 100,6,6,250] [--only ini|bry|bry2d]
  or, better, --tide-file 'eastcoast_tidestpxo9*.nc' in place of --tide-from
Writes OUTDIR/glorys_ini.nc, glorys_bry3d.nc (u, v, temp, salt, daily) and glorys_bry2d.nc (zeta, ubar, vbar with tide, every 30 minutes).
ROMS looks up each edge variable by itself, so the two edge files can have different times.
Tide: GLORYS has none. --tide-file adds all lines of the TPXO file, after checking them against the gauges at Bermuda and Duck.
--tide-from: nine tidal lines are fitted, point by point, to zeta, ubar and vbar in the old edge files (6 km run) and only the tidal part is used. In the 2018 6 km run that tide is
only about half of TPXO at the east and south edges.
Volume: one uniform velocity per day is taken off the flow through all edges, so the daily flow brings in no net water.
GLORYS daily means belong to noon: files stamped 00:00 are moved to 12:00. Its current is set to zero more than two of its cells into land."""
import sys,glob,argparse,datetime as dt,numpy as np
from netCDF4 import Dataset,num2date
from scipy.ndimage import map_coordinates,distance_transform_edt
REF=dt.datetime(2000,1,1); day=lambda s:(dt.datetime.fromisoformat(s)-REF).total_seconds()/86400
LINES=dict(M2=1.9322736,S2=2.,N2=1.8959820,K1=1.0027379,O1=.9295357,Q1=.8932441,M4=3.8645472,MS4=3.9322736,M6=5.7968208)   # cycles a day. K2 and P1 cannot be told from S2 and K1 in two months and are carried by them
def zz(h,ze,N,ts,tb,hc,w=False):                          # h, ze: points. Returns (levels, points)
    s=(np.arange(N+1)-N)/N if w else (np.arange(1,N+1)-N-.5)/N; c=(1-np.cosh(ts*s))/(np.cosh(ts)-1); c=(np.exp(tb*c)-1)/(1-np.exp(-tb)); return ze+(ze+h)*(hc*s[:,None]+h*c[:,None])/(hc+h)
class Glorys:
    def __init__(s,pat,lon,lat):
        s.F=sorted(glob.glob(pat)); s.rec={}
        if not s.F: raise SystemExit(f'STOP: no files match {pat}')
        for f in s.F:
            d=Dataset(f); t=d['time']; q=[(dt.datetime(*x.timetuple()[:6])-REF).total_seconds()/86400 for x in num2date(t[:],t.units,getattr(t,'calendar','standard'))]
            for r,x in enumerate(q): s.rec[round(np.floor(x+1e-6)+.5,3)]=(f,r)
        d=Dataset(s.F[0]); s.x,s.y,s.z=[np.asarray(d[k][:],float) for k in('longitude','latitude','depth')]; s.x=(s.x+180)%360-180
        if (np.diff(s.z)<0).any() or (np.diff(s.y)<0).any() or (np.diff(s.x)<0).any(): raise SystemExit('STOP: GLORYS longitude, latitude and depth must increase')
        if lon.min()<s.x[0] or lon.max()>s.x[-1] or lat.min()<s.y[0] or lat.max()>s.y[-1]: raise SystemExit(f'STOP: GLORYS covers {s.x[0]:.1f} to {s.x[-1]:.1f} E, {s.y[0]:.1f} to {s.y[-1]:.1f} N, not the whole 2 km grid')
        T=np.array(sorted(s.rec)); s.T=T; print(f'GLORYS: {len(T)} days, {REF+dt.timedelta(T[0])} to {REF+dt.timedelta(T[-1])}, {len(s.z)} levels to {s.z[-1]:.0f} m')
        s.fill=None
    def need(s,a,b):
        w=[x for x in np.arange(np.floor(a-.5)+.5,np.ceil(b+.5)+.5) if x<b+1]; m=[str((REF+dt.timedelta(x)).date()) for x in w if round(x,3) not in s.rec]
        if m: raise SystemExit('STOP: GLORYS days missing: '+' '.join(m))
        return w
    def get(s,t):                                         # one day, land filled
        f,r=s.rec[round(t,3)]; d=Dataset(f); q=lambda n:d[n][r]; T,S,U,V,Z=[np.ma.filled(q(n).astype(float),np.nan) for n in('thetao','so','uo','vo','zos')]; wet=np.isfinite(T)
        if s.fill is None or not (s.wet==wet).all():
            s.wet=wet; s.fill=[distance_transform_edt(~w,return_indices=True) if w.any() else None for w in wet]
        for k,w in enumerate(s.fill):
            for A in(T,S): A[k]=A[k][tuple(w[1])] if w is not None else A[k-1]
            for A in(U,V): A[k]=np.where(w[0]<=2,np.nan_to_num(A[k])[tuple(w[1])],0.) if w is not None else 0.
        zw=np.isfinite(Z); Z=Z[tuple(distance_transform_edt(~zw,return_distances=False,return_indices=True))]; return T,S,U,V,Z
def to_points(G,F,lon,lat,h,L):                           # -> temp, salt, u east, v north on ROMS levels, and zeta. lon, lat, h: points
    c=[np.interp(lat,G.y,np.arange(G.y.size)),np.interp(lon,G.x,np.arange(G.x.size))]; I=lambda A:map_coordinates(A,c,order=1); ze=I(F[4]); z=-zz(h,ze,*L); i=np.clip(np.searchsorted(G.z,z),1,G.z.size-1); w=np.clip((z-G.z[i-1])/(G.z[i]-G.z[i-1]),0,1); o=[]
    for A in F[:4]: P=np.array([I(a) for a in A]); o.append((1-w)*np.take_along_axis(P,i-1,0)+w*np.take_along_axis(P,i,0))
    return o+[ze]
def patch(G,F,g,js,is_,L):                                # a block of the 2 km grid -> model variables there
    s=np.s_[js,is_]; h,m,an=g['h'][s],g['mask_rho'][s],g['angle'][s]; sh=h.shape; T,S,U,V,Z=to_points(G,F,g['lon_rho'][s].ravel(),g['lat_rho'][s].ravel(),h.ravel(),L); f=lambda A:A.reshape(A.shape[:-1]+sh)
    w=(f(U)+1j*f(V))*np.exp(-1j*an); H=f(np.diff(zz(h.ravel(),Z,*L,True),axis=0)); a2=lambda q:.5*(q[...,1:]+q[...,:-1]); a1=lambda q:.5*(q[...,1:,:]+q[...,:-1,:]); u=a2(w.real)*m[:,1:]*m[:,:-1]; v=a1(w.imag)*m[1:]*m[:-1]; hu,hv=a2(H),a1(H)
    return dict(temp=f(T)*m,salt=f(S)*m,zeta=f(Z)*m,u=u,v=v,ubar=(u*hu).sum(0)/hu.sum(0),vbar=(v*hv).sum(0)/hv.sum(0))
def tide_fit(t,Y):                                        # Y (time, points) -> complex amplitude of each line, share of the fast variance explained
    x=t-t.mean(); n=int((t[-1]-t[0])/3.4); per=(t[-1]-t[0])*1.02; w=2*np.pi*np.array(list(LINES.values())); B=[np.ones_like(x),x/x.max()]+[f(2*np.pi*k*x/per) for k in range(1,n+1) for f in(np.cos,np.sin)]; nb=len(B); B+=[f(q*t) for q in w for f in(np.cos,np.sin)]
    B=np.array(B).T; c=np.linalg.lstsq(B,Y,rcond=None)[0]; slow=B[:,:nb]@c[:nb]; td=B[:,nb:]@c[nb:]; a=c[nb::2]-1j*c[nb+1::2]; return a,1-((Y-slow-td)**2).sum()/max(((Y-slow)**2).sum(),1e-30)
def tide_at(t,a): return np.real(np.exp(2j*np.pi*np.outer(t,np.array(list(LINES.values()))))@a)
def old_edges(files,names):
    R={n:[] for n in names}; T=[]
    for f in files:
        d=Dataset(f); t=np.asarray(d['bry_time'][:],float); u=getattr(d['bry_time'],'units','days')
        if 'second' in u or t.max()>1e5: t=t/86400
        T.append(t)
        for n in names: R[n].append(np.nan_to_num(np.ma.filled(d[n][:].astype(float),0.)))
    T=np.concatenate(T); o=np.unique(np.round(T*1440),return_index=True)[1]; return T[o],{n:np.concatenate(v)[o] for n,v in R.items()}
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
    a('grid'); a('out'); a('start'); a('end'); a('--glorys',required=True); a('--tide-from',nargs='+'); a('--no-tide',action='store_true'); a('--tide-file'); a('--old'); a('--no-gauge-check',action='store_true'); a('--levels',default='100,6,6,250'); a('--only',choices=['ini','bry','bry2d']); o=p.parse_args()
    L=o.levels.split(','); L=(int(L[0]),*map(float,L[1:])); d=Dataset(o.grid); g={k:np.asarray(d[k][:],float) for k in('lon_rho','lat_rho','h','mask_rho','angle','pm','pn')}; g['lon_rho']=(g['lon_rho']+180)%360-180; g['mask_rho']=(g['mask_rho']>0).astype(float); M,X=g['h'].shape; t0,t1=day(o.start),day(o.end)
    if not o.only=='ini' and not o.tide_from and not o.tide_file and not o.no_tide: raise SystemExit('STOP: give --tide-file or --tide-from, or no tide would enter any grid')
    G=Glorys(o.glorys,g['lon_rho'],g['lat_rho']); W=G.need(t0,t1); DM=dict(xi_rho=X,eta_rho=M,xi_u=X-1,eta_v=M-1,s_rho=L[0]); R=('eta_rho','xi_rho'); VD=dict(zeta=R,ubar=('eta_rho','xi_u'),vbar=('eta_v','xi_rho'),u=('eta_rho','xi_u'),v=('eta_v','xi_rho'),temp=R,salt=R); D3=('u','v','temp','salt')
    def new(fn,**x):
        q=Dataset(fn,'w',format='NETCDF3_64BIT_OFFSET'); q.theta_s,q.theta_b,q.hc=L[1:]; q.source='GLORYS daily means, '+o.glorys
        for k,v in {**DM,**x}.items(): q.createDimension(k,v)
        return q
    if o.only in(None,'ini'):
        lo=[x for x in W if x<=t0][-1]; f=(t0-lo); F=G.get(lo); 
        if f>0: F=[(1-f)*A+f*B for A,B in zip(F,G.get(lo+1))]
        q=new(o.out+'/glorys_ini.nc',time=None); v=q.createVariable('ocean_time','f8',('time',)); v.units='second'; v[0]=t0*86400
        for n in VD: q.createVariable(n,'f4' if n in D3 else 'f8',('time',)+(('s_rho',) if n in D3 else ())+VD[n])
        st={}; B=40
        for j in range(0,M,B):
            e=min(j+B,M); P=patch(G,F,g,np.s_[j:min(e+1,M)],np.s_[:],L)      # one more row, for v
            for n,A in P.items():
                k=min(e,M-1)-j if n in('v','vbar') else e-j; A=A[...,:k,:]; q[n][(0,)+(slice(None),)*(A.ndim-2)+(slice(j,j+k),)]=A; ww=g['mask_rho'][j:e]>0
                if n in('temp','salt') and ww.any(): A=A[:,ww]
                if A.size: s=st.setdefault(n,[9e9,-9e9]); s[0]=min(s[0],A.min()); s[1]=max(s[1],A.max())
        q.close(); print('start file, wet cells: '+', '.join('%s %.2f to %.2f'%(n,*v) for n,v in st.items()))
        if not(-2.5<st['temp'][0] and st['temp'][1]<35 and 0<=st['salt'][0] and st['salt'][1]<40 and max(map(abs,st['u']+st['v']))<3.5): raise SystemExit('STOP: values out of range')
    if o.only=='ini': return
    E={k:v for k,v in dict(west=(np.s_[:],np.s_[:2]),east=(np.s_[:],np.s_[-2:]),south=(np.s_[:2],np.s_[:]),north=(np.s_[-2:],np.s_[:])).items() if (g['mask_rho'][v].min(1 if k in('west','east') else 0)>0).sum()>1}
    cut=lambda A,n,e:A[...,0 if e=='west' else -1] if e in('west','east') else A[...,0 if e=='south' else -1,:]      # the outermost points of each variable
    area={e:cut(.5*(g['h'][s][:,1:]+g['h'][s][:,:-1])*g['mask_rho'][s][:,1:]*g['mask_rho'][s][:,:-1]/(.5*(g['pn'][s][:,1:]+g['pn'][s][:,:-1])),'u',e) if e in('west','east') else cut(.5*(g['h'][s][1:]+g['h'][s][:-1])*g['mask_rho'][s][1:]*g['mask_rho'][s][:-1]/(.5*(g['pm'][s][1:]+g['pm'][s][:-1])),'v',e) for e,s in E.items()}
    for e in area: area[e]=area[e].copy(); area[e][[0,-1]]=0      # corner points lie outside the model's interior
    sg=dict(west=1,east=-1,south=1,north=-1); nor=lambda e:'u' if e in('west','east') else 'v'; tot=sum(x.sum() for x in area.values()); REC=[]; cor=[]
    for t in W:
        F=G.get(t); r={}
        for e,s in E.items():
            for n,A in patch(G,F,g,*s,L).items(): r[f'{n}_{e}']=cut(A,n,e).copy()
        c=sum(sg[e]*(r[f'{nor(e)}bar_{e}']*area[e]).sum() for e in E)/tot; cor.append(c*tot/1e6)
        for e in E:
            on=area[e]>0
            for n in(nor(e),nor(e)+'bar'): r[f'{n}_{e}'][...,on]-=sg[e]*c
        REC.append(r)
    print(f'edges {" ".join(E)}: {len(W)} days. Net inflow taken off: mean {np.mean(cor):.2f}, largest {np.max(np.abs(cor)):.2f} Sv ({np.max(np.abs(cor))*1e8/tot:.2f} cm/s)')
    def bry(fn,t,vals,ns):
        q=new(fn,bry_time=len(t)); v=q.createVariable('bry_time','f8',('bry_time',)); v.units='days'; v[:]=t
        for n in ns:
            for e in E: q.createVariable(f'{n}_{e}','f8',('bry_time',)+(('s_rho',) if n in D3 else ())+(VD[n][0 if e in('west','east') else 1],))[:]=vals(n,e)
        q.close()
    if o.only!='bry2d': bry(o.out+'/glorys_bry3d.nc',W,lambda n,e:np.array([r[f'{n}_{e}'] for r in REC]),D3)
    two=('zeta','ubar','vbar'); tt=np.arange(round((t0-.5)*48),round((t1+.5)*48)+1)/48.; A={}
    if o.tide_file:
        import tpxo; w,T=tpxo.load(o.tide_file); print('tide file: periods in hours '+' '.join('%.2f'%(2*np.pi/x/3600) for x in w))
        if o.no_gauge_check: print('gauge check skipped')
        else: raw=T['ssh']; tpxo.check(w,T,g['lon_rho'],g['lat_rho'],g['mask_rho'],1e-3/np.median(g['pm']),(t0+t1)/2)
        k=tpxo.line(w,'M2'); T['u']*=g['mask_rho'][:,1:]*g['mask_rho'][:,:-1]; T['v']*=g['mask_rho'][1:]*g['mask_rho'][:-1]; T['ssh']*=g['mask_rho']
        for e in E:
            for n,s in zip(two,('ssh','u','v')): A[f'{n}_{e}']=cut(T[s],n,e).copy()
            z,q=np.abs(A[f'zeta_{e}'][k]),np.abs(A[f'{nor(e)}bar_{e}'][k]); print('  edge %-5s TPXO M2 height: median %.3f, largest %.3f m. Current through the edge: median %.3f, largest %.3f m/s'%(e,np.median(z[z>0]),z.max(),np.median(q[q>0]),q.max()))
            if not o.no_gauge_check: d=np.abs(cut(T['ssh']-raw*g['mask_rho'],'zeta',e)[k]); print(f'             repaired near land: {int((d>.005).sum())} of {int((z>0).sum())} points, largest change {d.max():.3f} m')
            if o.old:
                x=Dataset(o.old); a,_=tide_fit(np.asarray(x['bry_time'][:],float),np.asarray(x[f'zeta_{e}'][:],float)); r=np.vdot(A[f'zeta_{e}'][k],a[0])/np.vdot(A[f'zeta_{e}'][k],A[f'zeta_{e}'][k]); print('             the edge file it replaces: %.2f of TPXO in height, %+.0f deg in phase'%(abs(r),np.degrees(np.angle(r))))
        tide=lambda t,a:tpxo.at(t,w,a)
    elif o.tide_from and not o.no_tide:
        tide=tide_at
        t,Y=old_edges(o.tide_from,[f'{n}_{e}' for n in two for e in E]); dt_=np.median(np.diff(t)); print(f'old edge files: {len(t)} records every {dt_*24:.2f} h, {REF+dt.timedelta(t[0])} to {REF+dt.timedelta(t[-1])}')
        if dt_>1.1/8: raise SystemExit('STOP: the old edge files are too coarse in time to hold a tide (need 3 hours or finer)')
        if t[-1]-t[0]<29: raise SystemExit('STOP: need at least 29 days of old edge data to separate the tidal lines')
        if t[0]>t0+.1 or t[-1]<t1-3: print(f'NOTE: the tide is fitted to {t[-1]-t[0]:.0f} days that do not span the whole run; it is extended with the same lines')
        for k,y in Y.items():
            A[k],s=tide_fit(t,y); m2=np.abs(A[k][0]); 
            if k.startswith('zeta') or k==f'{nor(k.split("_")[1])}bar_{k.split("_")[1]}': wet=m2>0; print('  %-11s M2 amplitude median %.3f, largest %.3f %s; the nine lines explain %.0f%% of the fast variance'%(k,np.median(m2[wet]),m2.max(),'m' if k[0]=='z' else 'm/s',100*s))
        z=np.median(np.concatenate([np.abs(A[f'zeta_{e}'][0]) for e in E]))
        if not .1<z<1.5: raise SystemExit(f'STOP: median M2 height at the edges is {z:.3f} m. Expected 0.3 to 0.5 m in the open western Atlantic: the old files may hold no tide')
    bry(o.out+'/glorys_bry2d.nc',tt,lambda n,e:np.array([np.interp(tt,W,c) for c in np.array([r[f'{n}_{e}'] for r in REC]).T]).T+(tide(tt,A[f'{n}_{e}'])if A else 0.),two); print('wrote start and edge files in',o.out)
if __name__=='__main__': main()
