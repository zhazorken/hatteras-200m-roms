#!/usr/bin/env python3
"""Does the flow across the 100 m isobath follow the meanders or the wind, at the surface and at depth? Uses the daily averages.
  python depth_exchange.py GRID.nc 'RUN/out/*_avg.*.nc' MEANDERS.npz OUT.npz [--top 20] [--jobs 16]
MEANDERS.npz comes from meander_exchange.py (edge of the Gulf Stream, meander phase, wind). Transport is positive onto the shelf.
Upper = the top 20 m, lower = 20 m to the bottom, all = both. Phase as there: 0 = crest, -180 to 0 = the leading side, which passes a place first.
Share explained: of the day-to-day changes of the transport of a sector (15-day running mean removed), by the meanders alone (edge position and the same
a quarter period later), by the wind alone (both components of the stress-like wind of that day), and by both. Two numbers each, so the comparison is fair.
p = share of time-shifted series (3 days or more) that do as well. With about 50 days it cannot be smaller than about 0.02."""
import sys,os,re,glob,argparse,numpy as np
from multiprocessing import Pool
from netCDF4 import Dataset
from scipy.ndimage import gaussian_filter
from scipy.signal import hilbert
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from meander_exchange import line,at,anomaly,shifts,SECT
def zw(h,ze,N,ts,tb,hc): s=(np.arange(N+1)-N)/N; c=(1-np.cosh(ts*s))/(np.cosh(ts)-1); c=(np.exp(tb*c)-1)/(1-np.exp(-tb)); q=(hc*s[:,None]+h*c[:,None])/(hc+h); return ze+(ze+h)*q
def job(a):
    F,(j0,j1,i0,i1),X,Nn,h,top=a; d=Dataset(F[0]); t=np.asarray(d['ocean_time'][:],float)/86400; N=len(d.dimensions['s_rho']); par=[float(getattr(d,k)) for k in('theta_s','theta_b','hc')]; d.close()
    B={n:np.zeros((len(t),)+((N,) if n!='zeta' else ())+(j1-j0,i1-i0),'f4') for n in('u','v','zeta')}
    for f in F:
        with Dataset(f) as d:
            q=[int(x) for x in np.atleast_1d(d.partition)] if hasattr(d,'partition') else [0,1,1,1]
            for n,A in B.items():
                v=d[n]; J,I=max(q[3]-1-('eta_v' in v.dimensions),0),max(q[2]-1-('xi_u' in v.dimensions),0); a,b=max(J,j0),min(J+v.shape[-2],j1); c,e=max(I,i0),min(I+v.shape[-1],i1)
                if a<b and c<e: x=np.ma.filled(v[...,a-J:b-J,c-I:e-I],0.); x[abs(x)>1e3]=0; A[...,a-j0:b-j0,c-i0:e-i0]=x
    u,v=B['u'],B['v']; u[...,1:]=.5*(u[...,1:]+u[...,:-1]); v[...,1:,:]=.5*(v[...,1:,:]+v[...,:-1,:]); x,y=X[:,0]-i0,X[:,1]-j0; i,j=np.floor(x).astype(int),np.floor(y).astype(int); fx,fy=x-i,y-j
    s=lambda A:(A[...,j,i]*(1-fx)+A[...,j,i+1]*fx)*(1-fy)+(A[...,j+1,i]*(1-fx)+A[...,j+1,i+1]*fx)*fy
    on=s(u)*Nn[:,0]+s(v)*Nn[:,1]; ze=s(B['zeta']); o=np.zeros((len(t),2,len(X)))
    for k in range(len(t)):
        z=zw(h,ze[k],N,*par); cut=np.clip(ze[k]-top,z[:-1],z[1:]); o[k,0]=(on[k]*(z[1:]-cut)).sum(0); o[k,1]=(on[k]*(cut-z[:-1])).sum(0)
    return t,o                                            # m2/s, onto the shelf: upper, lower
def r2(y,P): P=np.c_[np.ones(len(y)),P]; r=y-P@np.linalg.lstsq(P,y,rcond=None)[0]; return 1-(r@r)/((y-y.mean())@(y-y.mean()))
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
    a('grid'); a('files'); a('meanders'); a('out'); a('--top',type=float,default=20.); a('--jobs',type=int,default=16); o=p.parse_args(); Z=np.load(o.meanders)
    g=Dataset(o.grid); G=lambda n:np.asarray(g[n][:],float); h,m,lon,lat=G('h'),G('mask_rho')>0,(G('lon_rho')+180)%360-180,G('lat_rho'); dx=1/np.sqrt(G('pm')*G('pn')).mean()/1000
    hs=gaussian_filter(np.where(m,h,0.),max(6/dx,1)); jj,ii=np.where((lon>-79.5)&(lon<-73)&(lat>32)&(lat<37.5)); box=(jj.min(),jj.max()+1,ii.min(),ii.max()+1); P2,_,_=line(hs,lat,dx,box,200,25,10); P1,_,N1=line(hs,lat,dx,box,100,8,2); y2,y1=at(lat,P2),at(lat,P1); hp=at(h,P1)
    if len(P2)!=len(Z['lat200']) or abs(y2-Z['lat200']).max()>1e-3: raise SystemExit('STOP: the meander file was made on another grid')
    pad=(int(P1[:,1].min())-2,int(P1[:,1].max())+4,int(P1[:,0].min())-2,int(P1[:,0].max())+4); H={}
    for f in [f for q in o.files.split(',') for f in sorted(glob.glob(os.path.expanduser(q)))]: r=re.match(r'(.*\.\d{14})\.\d+\.nc$',f); H.setdefault(r[1] if r else f,[]).append(f)
    H=[v for k,v in H.items() if len(v)>1 or k+'.nc' not in H]
    if not H: raise SystemExit('STOP: no files match '+o.files)
    K=set()
    for f in H[0]:
        with Dataset(f) as d:
            q=[int(x) for x in np.atleast_1d(d.partition)] if hasattr(d,'partition') else [0,1,1,1]; j,i=q[3]-1,q[2]-1
            if j-1<pad[1] and j+len(d.dimensions['eta_rho'])>pad[0] and i-1<pad[3] and i+len(d.dimensions['xi_rho'])>pad[2]: K.add(f.split('.')[-2] if len(H[0])>1 else '')
    with Pool(o.jobs) as pool: R=list(pool.imap(job,[([f for f in v if len(v)==1 or f.split('.')[-2] in K],pad,P1,N1,hp,o.top) for v in H]))
    t=np.concatenate([r[0] for r in R]); T=np.concatenate([r[1] for r in R]); k=np.argsort(t); t,T=t[k],T[k]; k=np.r_[True,np.diff(t)>.5]; t,T=t[k],T[k]; tm=Z['t']; k=(t>=tm[0]+.45)&(t<=tm[-1]-.45); t,T=t[k],T[k]
    if len(t)<20 or abs(np.diff(t)-1).max()>.02: raise SystemExit(f'STOP: {len(t)} daily averages, not one a day without gaps')
    day=lambda A:np.stack([A[abs(tm-q)<=.5].mean(0) for q in t]); an=day(Z['anom']); an=anomaly(an,t); hb=hilbert(np.nan_to_num(-an),axis=0); ph=np.angle(hb); T=np.concatenate([T,T.sum(1,keepdims=True)],1); LAY=('upper','lower','all'); n=len(t); S=shifts(n,1.)
    wind=None
    if 'wind' in Z.files: tw=tm[Z['wind_ok']]; ok=(t>=tw[0]+.45)&(t<=tw[-1]-.45); wind=ok,anomaly(day(Z['wind']),t)
    loc=[np.flatnonzero((lambda r:r<=max(14,r.min()+8))(np.hypot(*((P1-q)*dx).T))) for q in P2]; Q=np.stack([T[:,:,k].mean(2) for k in loc],2); dl=2e3     # m2/s near each line
    print(f'{n} daily averages, {len(K)} pieces each. Depth along the line {np.percentile(hp,5):.0f} to {np.percentile(hp,95):.0f} m (5th to 95th percentile)\n\nTRANSPORT ACROSS THE 100 m ISOBATH, Sv, positive onto the shelf (daily, each 2 km counted by its own sign)\nsector      length  layer    net   (day to day)  onshore  offshore'); out=dict(t=t,T=T,lat100=y1,lat200=y2,Q=Q,anom=an)
    sec={nm:((y1>=a0)&(y1<a1),[j for j in range(len(P2)) if a0<=y2[j]<a1 and np.isfinite(Z['anom'][0,j])]) for nm,(a0,a1) in SECT.items()}; N={}
    for nm,(k1,_) in sec.items():
        for l,ln in enumerate(LAY): x=T[:,l][:,k1]*dl/1e6; N[nm,l]=x.sum(1); print(f'{nm if not l else "":10s} {f"{k1.sum()*2} km" if not l else "":>7s}  {ln:6s} {x.sum(1).mean():+6.2f}   ({x.sum(1).std():4.2f})     {np.maximum(x,0).sum(1).mean():+6.2f}   {np.minimum(x,0).sum(1).mean():+6.2f}')
    print('\nMEANDER PHASE  transport per meter of shelf break, m2/s\nsector     layer   strongest offshore flow at   amplitude   p      by phase, -180 to 180 (leading side first)'); ed=np.linspace(-np.pi,np.pi,7)
    for nm,(_,k) in sec.items():
        if len(k)<3: print(f'{nm:10s} too few places with a clear edge'); continue
        for l,ln in enumerate(LAY):
            x=anomaly(Q[:,l][:,k],t); e=np.exp(-1j*ph[:,k]); F=2*(x*e).mean(); c=[abs(2*(np.roll(x,r,0)*e).mean()) for r in S]; pv=(1+sum(np.array(c)>=abs(F)))/(1+len(c)); off=-np.degrees(np.angle(-F)); side='leading side' if -157.5<off<-22.5 else 'crest' if abs(off)<=22.5 else 'trailing side' if 0<off<157.5 else 'trough'
            b=[x[(ph[:,k]>=u)&(ph[:,k]<w)].mean() for u,w in zip(ed[:-1],ed[1:])]; print(f'{nm if not l else "":10s} {ln:6s} {off:+5.0f} deg, {side:15s} {abs(F):8.2f}  {pv:5.3f}   '+' '.join(f'{q:+.2f}' for q in b)); out[f'comp_{nm}_{ln}']=np.array(b)
    print('\nSHARE OF THE DAY-TO-DAY CHANGE EXPLAINED (p)\nsector     layer   meanders       wind           both     days')
    for nm,(_,k) in sec.items():
        if len(k)<3: continue
        c=k[len(k)//2]; ok,w=(wind if wind is not None and wind[0].sum()>=20 else (np.ones(n,bool),None)); A=np.c_[hb[ok,c].real,hb[ok,c].imag]; nn=int(ok.sum()); Sh=shifts(nn,1.)
        for l,ln in enumerate(LAY):
            y=anomaly(N[nm,l][:,None],t)[ok,0]; f=lambda P:(lambda r:(r,(1+sum(r2(np.roll(y,s),P)>=r for s in Sh))/(1+len(Sh))))(r2(y,P)); a=f(A); s=f'{nm if not l else "":10s} {ln:6s} {100*a[0]:4.0f}% ({a[1]:.2f})'
            if w is not None: b=f(w[ok]); s+=f'   {100*b[0]:4.0f}% ({b[1]:.2f})   {100*r2(y,np.c_[A,w[ok]]):4.0f}%'
            print(s+f'     {nn}')
    print(f'Two numbers fitted to {nn} days explain about {200/(nn-1):.0f}% by chance if days were independent, and more here, because neighboring days are alike.')
    np.savez_compressed(o.out,**{k:(v.astype('f4') if v.dtype=='f8' and k!='t' else v) for k,v in out.items()}); print(f'\nwrote {o.out}\nDEPTH DONE')
if __name__=='__main__': main()
