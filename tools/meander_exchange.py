#!/usr/bin/env python3
"""First look at Gulf Stream meanders and surface flow across the shelf break, from hourly surface fields.
  python meander_exchange.py GRID.nc 'RUN/out/*_rnd.*.nc' OUT.npz [--days 2018-05-01 2018-06-24] [--wind BULK.nc] [--altimetry FILE.nc] [--jobs 16]
Edge of the Gulf Stream: on lines across the 200 m isobath every 10 km, the place on the shelf side where the flow along the slope falls to half of its
largest value. Tides are removed first (running means of 24, 24 and 25 h). Meanders: the edge minus its 15-day running mean. A crest is a time when the edge
is closest to the shelf. Phase 0 = crest; meanders move northeast, so the leading side of a crest (phase -180 to 0) passes a fixed place first.
Flow across the shelf break: SURFACE velocity across the 100 m isobath, positive onto the shelf. It is not the transport over the full depth.
p values: the flow series is shifted in time (at least 3 days, wrapped around) up to 999 times; p = share of shifts that do as well by chance.
The files can be several patterns with commas between them, such as a run and its continuation.
Short records hold few meanders: read this as a hint, not a result."""
import sys,os,re,glob,argparse,datetime as dt,numpy as np
from multiprocessing import Pool
from netCDF4 import Dataset,num2date
from scipy.ndimage import gaussian_filter,gaussian_filter1d,uniform_filter1d,map_coordinates
from scipy.signal import find_peaks,hilbert
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from make_sections import contour
REF=dt.datetime(2000,1,1); S0,S1=-60,200; SECT=dict(Carolina=(33.0,34.5),Hatteras=(34.5,35.5),north=(35.5,36.7)); NAMED=(('33.6N',33.6),('34.1N',34.1),('A8 34.6N',34.571),('A6 35.0N',34.952),('35.5N',35.5),('36.2N',36.2))
def job(a):
    F,(j0,j1,i0,i1),X,d0,d1=a; d=Dataset(F[0]); t=np.asarray(d['ocean_time'][:],float)/86400; d.close(); k=np.flatnonzero((t>=d0-1e-6)&(t<=d1+1e-6))
    if not k.size: return t[k],None
    k0,k1=k[0],k[-1]+1; B=[np.zeros((k1-k0,j1-j0,i1-i0),'f4') for _ in 'uv']
    for f in F:
        with Dataset(f) as d:
            q=[int(x) for x in np.atleast_1d(d.partition)] if hasattr(d,'partition') else [0,1,1,1]
            for A,n in zip(B,('u_surf','v_surf')):
                v=d[n]; J,I=max(q[3]-1-('eta_v' in v.dimensions),0),max(q[2]-1-('xi_u' in v.dimensions),0); a,b=max(J,j0),min(J+v.shape[1],j1); c,e=max(I,i0),min(I+v.shape[2],i1)      # u and v pieces after the first start one point earlier
                if a<b and c<e: x=np.ma.filled(v[k0:k1,a-J:b-J,c-I:e-I],0.); x[abs(x)>1e3]=0; A[:,a-j0:b-j0,c-i0:e-i0]=x
    u,v=B; u[:,:,1:]=.5*(u[:,:,1:]+u[:,:,:-1]); v[:,1:]=.5*(v[:,1:]+v[:,:-1])       # to rho points (u(i) is east of rho(i) in 0-based indices)
    x,y=X[:,0]-i0,X[:,1]-j0; i,j=np.floor(x).astype(int),np.floor(y).astype(int); fx,fy=(x-i).astype('f4'),(y-j).astype('f4')
    s=lambda A:(A[:,j,i]*(1-fx)+A[:,j,i+1]*fx)*(1-fy)+(A[:,j+1,i]*(1-fx)+A[:,j+1,i+1]*fx)*fy
    return t[k0:k1],np.stack([s(u),s(v)],-1)
def godin(x):
    for n in(24,24,25): c=np.cumsum(np.concatenate([np.zeros((1,)+x.shape[1:]),x]),0); x=(c[n:]-c[:-n])/n
    return x                                              # n hours shorter at the ends; centred: starts 35 h later
def edge(U,s):
    """U(time,station,s): flow along the slope -> km of the shelf-side edge at half of the largest speed; NaN if there is no stream"""
    U=uniform_filter1d(U,max(1,int(10/(s[1]-s[0]))),axis=-1); m=U.argmax(-1); E=np.full(m.shape,np.nan)
    for a in np.ndindex(m.shape):
        r=U[a]; k=m[a]; h=r[k]/2
        if r[k]<.4: continue
        q=np.flatnonzero(r[:k]<h)
        if q.size: q=q[-1]; E[a]=s[q]+(h-r[q])/(r[q+1]-r[q])*(s[1]-s[0])
    return E
def fill(E):
    x=np.arange(len(E)); o=E.copy()
    for j in range(E.shape[1]):
        g=np.isfinite(E[:,j]); o[:,j]=np.interp(x,x[g],E[g,j]) if g.mean()>.7 else np.nan
    return o
def anomaly(E,t):                                         # minus the 15-day running mean (shorter at the ends)
    w=(abs(t[:,None]-t[None])<=7.5).astype(float); return E-w@E/w.sum(1)[:,None]
def crests(a,t,p): dtt=t[1]-t[0]; return find_peaks(-gaussian_filter1d(a,.25/dtt),prominence=p,distance=max(1,int(1.5/dtt)))[0]
def shifts(n,step): m=int(np.ceil(3/step)); r=np.arange(m,n-m); return r if len(r)<=999 else np.unique(np.linspace(r[0],r[-1],999).astype(int))
def lagr(x,y,L):                                          # correlation of y(t+lag) with x(t)
    o=[]
    for l in L:
        a,b=(x[:len(x)-l],y[l:]) if l>=0 else (x[-l:],y[:l]); a,b=a-a.mean(),b-b.mean(); o.append((a*b).sum()/np.sqrt((a*a).sum()*(b*b).sum()))
    return np.array(o)
def best(x,y,L,step):
    r=lagr(x,y,L); k=abs(r).argmax(); q=[abs(lagr(x,np.roll(y,s),L)).max() for s in shifts(len(x),step)[::2]]; return r[k],L[k]*step*24,(1+sum(np.array(q)>=abs(r[k])))/(1+len(q))
def at(A,p): return map_coordinates(A,[p[...,1],p[...,0]],order=1,mode='nearest')
def line(hs,lat,dx,B,z,sm,ds):                                    # isobath every ds km, smoothed over sm km, southwest to northeast, with unit vectors along it and onto the shelf
    b0,b1,c0,c1=B; q=contour(hs[b0:b1,c0:c1],z)+[c0,b0]; e=lambda q,d:(lambda s:(lambda r:np.c_[np.interp(r,s,q[:,0]),np.interp(r,s,q[:,1])])(np.arange(0,s[-1],d)))(np.r_[0,np.cumsum(np.hypot(*np.diff(q,axis=0).T))])
    q=e(q,1.); q=np.c_[[gaussian_filter1d(q[:,k],sm/dx,mode='nearest') for k in(0,1)]].T; q=e(q,ds/dx)
    if at(lat,q[-1:])[0]<at(lat,q[:1])[0]: q=q[::-1]
    t=np.gradient(q,axis=0); t/=np.hypot(*t.T)[:,None]; n=np.c_[-t[:,1],t[:,0]]; y=at(lat,q); k=(y>32.9)&(y<36.8); return q[k],t[k],n[k]
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
    a('grid'); a('files'); a('out'); a('--days',nargs=2,default=['2018-05-01','2018-06-24']); a('--wind'); a('--altimetry'); a('--jobs',type=int,default=16); o=p.parse_args()
    D0,D1=[(dt.datetime.fromisoformat(x)-REF).days for x in o.days]; g=Dataset(o.grid); G=lambda n:np.asarray(g[n][:],float); h,m,lon,lat,ang=G('h'),G('mask_rho')>0,(G('lon_rho')+180)%360-180,G('lat_rho'),G('angle'); dx=1/np.sqrt(G('pm')*G('pn')).mean()/1000
    hs=gaussian_filter(np.where(m,h,0.),max(6/dx,1)); box=(lon>-79.5)&(lon<-73)&(lat>32)&(lat<37.5); jj,ii=np.where(box); b0,b1,c0,c1=jj.min(),jj.max()+1,ii.min(),ii.max()+1
    P2,T2,N2=line(hs,lat,dx,(b0,b1,c0,c1),200,25,10); P1,T1,N1=line(hs,lat,dx,(b0,b1,c0,c1),100,8,2); s=np.arange(S0,S1+2,2.); C=P2[:,None]-s[None,:,None]/dx*N2[:,None]; ns=len(P2); X=np.vstack([C.reshape(-1,2),P1])      # s > 0 is offshore
    M,L=h.shape; X=np.clip(X,1,[L-3,M-3]); pad=(int(X[:,1].min())-2,int(X[:,1].max())+4,int(X[:,0].min())-2,int(X[:,0].max())+4); pad=(max(pad[0],0),min(pad[1],M),max(pad[2],0),min(pad[3],L))
    H={}
    for f in [f for q in o.files.split(',') for f in sorted(glob.glob(os.path.expanduser(q)))]: r=re.match(r'(.*\.\d{14})\.\d+\.nc$',f); H.setdefault(r[1] if r else f,[]).append(f)
    if not H: raise SystemExit('STOP: no files match '+o.files)
    lo,hi=REF+dt.timedelta(D0-32),REF+dt.timedelta(D1); H=[v for k,v in H.items() if (len(v)>1 or k+'.nc' not in H) and (lambda z:lo<=z<=hi)(dt.datetime.strptime(re.search(r'\.(\d{14})',k)[1],'%Y%m%d%H%M%S'))]
    def near(v):                                          # only the pieces that touch the box, from the first set
        K=set()
        for f in v:
            with Dataset(f) as d:
                q=[int(x) for x in np.atleast_1d(d.partition)] if hasattr(d,'partition') else [0,1,1,1]; j,i=q[3]-1,q[2]-1; e=len(d.dimensions['eta_rho']),len(d.dimensions['xi_rho'])
                if j-1<pad[1] and j+e[0]>pad[0] and i-1<pad[3] and i+e[1]>pad[2]: K.add(re.search(r'\.(\d+)\.nc$',f)[1] if len(v)>1 else None)
        return K
    K=near(H[0]); A=[([f for f in v if len(v)==1 or re.search(r'\.(\d+)\.nc$',f)[1] in K],pad,X,D0,D1) for v in H]; print(f'{len(A)} sets of output files, {len(K)} pieces each, {ns} lines across the slope',flush=True)
    with Pool(o.jobs) as pool: R=[r for r in pool.imap(job,A) if r[1] is not None]
    t=np.concatenate([r[0] for r in R]); W=np.concatenate([r[1] for r in R]).astype('f8'); k=np.argsort(t); t,W=t[k],W[k]; k=np.r_[True,np.diff(t)>.01]; t,W=t[k],W[k]
    if abs(np.diff(t)*24-1).max()>.02: raise SystemExit(f'STOP: the records are not hourly without gaps (longest step {np.diff(t).max()*24:.1f} h)')
    if len(t)<24*10: raise SystemExit('STOP: fewer than 10 days of records')
    W=godin(W)[::3]; t=(t[35]+np.arange(len(t)-70)/24)[::3][:len(W)]; step=t[1]-t[0]; n1=ns*len(s); V=W[:,:n1].reshape(len(t),ns,len(s),2); al=(V*T2[None,:,None]).sum(-1); on=(W[:,n1:]*N1[None]).sum(-1)
    y2,y1=at(lat,P2),at(lat,P1); E=edge(al,s); gap=np.isnan(E).mean(0); E=fill(E); an=anomaly(E,t); dist=np.arange(ns)*10.
    print(f'\nMEANDERS  day {t[0]-D0:.1f} to {t[-1]-D0:.1f} after {o.days[0]}, {t[-1]-t[0]:.0f} days, tides removed\n{"place":10s} {"edge, mean":>11s} {"range (km)":>14s} {"rms":>5s}  crests >10 km, >5 km  dates of crests >10 km')
    st=[(nm,int(abs(y2-la).argmin())) for nm,la in NAMED]; day=lambda q:(REF+dt.timedelta(q)).strftime('%d%b')
    for nm,j in st:
        if np.isnan(E[0,j]): print(f'{nm:10s} no clear edge in {100*gap[j]:.0f}% of the record'); continue
        c=crests(an[:,j],t,10); print(f'{nm:10s} {E[:,j].mean():11.0f} {E[:,j].min():6.0f} to {E[:,j].max():4.0f} {an[:,j].std():5.1f}  {len(c):13d} {len(crests(an[:,j],t,5)):6d}  '+' '.join(day(t[q]) for q in c))
    print('\nMOVEMENT  lag of the edge between places (downstream after upstream; PEACH: 25 h over 54 km from A8 to A6, about 50 km a day)')
    for (na,i),(nb,j) in zip(st[:-1],st[1:]):
        if np.isnan(an[0,[i,j]]).any(): continue
        Lg=np.arange(-int(1/step),int(5/step)+1); r=lagr(an[:,i],an[:,j],Lg); q=r.argmax(); d=(j-i)*10; v=f'{d/(Lg[q]*step):.0f} km a day' if Lg[q]>0 else 'no downstream movement seen'; print(f'  {na} to {nb}: {d} km, {Lg[q]*step*24:.0f} h, r = {r[q]:.2f}, {v}')
    wind=None
    if o.wind:
        d=Dataset(o.wind); tw=np.asarray(d['time'][:],float); gw={n:np.asarray(d[n][:],float) for n in('lat_rho','lon_rho')} if 'lat_rho' in d.variables else None; e=d['uwnd'].shape[1]; J=[int(e*q) for q in(.3,.5,.7)]
        k=np.flatnonzero((tw>=D0-2)&(tw<=D1+.1)); w=np.zeros((len(k),2))
        for c,z in enumerate(k): w[c]=[np.mean([np.ma.filled(d[n][z,j],np.nan)[::10] for j in J]) for n in('uwnd','vwnd')]
        w=w*np.hypot(*w.T)[:,None]                        # like stress. The 600 m grid is tilted along the coast: its second axis runs along the shelf
        if abs(np.diff(tw[k])*24-1).max()<.02: w=godin(w); tw=tw[k][35:35+len(w)]; ok=(t>=tw[0])&(t<=tw[-1]); wind=(ok,np.c_[[np.interp(t,tw,w[:,c]) for c in(0,1)]].T)
        else: print('wind: not hourly, left out')
    out=dict(t=t,s=s,edge=E,anom=an,on=on,lat200=y2,lon200=at(lon,P2),lat100=y1,lon100=at(lon,P1),dist=dist,days0=D0); ph=np.angle(hilbert(np.nan_to_num(-an),axis=0))      # 0 = crest (edge nearest the shelf); grows with time
    near1=[np.flatnonzero(np.hypot(*((P1-p)*dx).T)<=max(14,np.hypot(*((P1-p)*dx).T).min()+8)) for p in P2]; q=np.stack([on[:,k].mean(1) for k in near1],1); qa=anomaly(q,t); out.update(phase=ph,q=q)
    print('\nSURFACE FLOW ACROSS THE 100 m ISOBATH, cm/s, positive onto the shelf\nsector      mean   onshore  offshore   strongest offshore flow at meander phase   amplitude   p      flow by phase, -180 to 180 (leading side first)')
    ed=np.linspace(-np.pi,np.pi,9)
    for nm,(a0,a1) in SECT.items():
        z=on[:,(y1>=a0)&(y1<a1)]*100; k=[j for j in range(ns) if a0<=y2[j]<a1 and np.isfinite(an[0,j])]
        if len(k)<3: print(f'{nm:10s} too few places with a clear edge'); continue
        Q=qa[:,k]*100; e=np.exp(-1j*ph[:,k]); F=2*(Q*e).mean(); q_=[abs(2*(np.roll(Q,r,0)*e).mean()) for r in shifts(len(t),step)]; pv=(1+sum(np.array(q_)>=abs(F)))/(1+len(q_)); off=-np.degrees(np.angle(-F)); b=[Q[(ph[:,k]>=l)&(ph[:,k]<u)].mean() for l,u in zip(ed[:-1],ed[1:])]
        side='leading side' if -157.5<off<-22.5 else 'crest' if abs(off)<=22.5 else 'trailing side' if off<157.5 and off>0 else 'trough'
        print(f'{nm:10s} {z.mean():5.1f} {np.maximum(z,0).mean():8.1f} {np.minimum(z,0).mean():9.1f}   {off:+5.0f} deg, {side:27s} {abs(F):9.1f}  {pv:5.3f}   '+' '.join(f'{x:+.1f}' for x in b)); out['comp_'+nm]=np.array(b)
    print('\nWHAT GOES WITH THE FLOW  largest correlation of the sector-mean flow, with p; positive lag = the flow comes later')
    for nm,(a0,a1) in SECT.items():
        k=[j for j in range(ns) if a0<=y2[j]<a1 and np.isfinite(an[0,j])]
        if len(k)<3: continue
        Q=qa[:,k].mean(1); mid=an[:,k[len(k)//2]]; r=best(mid,Q,np.arange(-int(3/step),int(3/step)+1),step); l=f'{nm:10s} edge of the stream r = {r[0]:+.2f} at {r[1]:+.0f} h (p {r[2]:.2f})'
        if wind is not None and wind[0].sum()>10/step:
            ok,w=wind; wa=anomaly(w,t)
            for c,n in((1,'wind along the shelf'),(0,'wind across it')): r=best(wa[ok,c],Q[ok],np.arange(0,int(2/step)+1),step); l+=f'; {n} r = {r[0]:+.2f} at {r[1]:+.0f} h (p {r[2]:.2f})'
        print(l)
    if wind is not None: out['wind']=wind[1]; out['wind_ok']=wind[0]
    if o.altimetry:
        d=Dataset(o.altimetry); f=d['time']; tt=np.array([(dt.datetime(*z.timetuple()[:6])-REF).total_seconds()/86400 for z in num2date(f[:],f.units,getattr(f,'calendar','standard'))]); k=np.flatnonzero((tt>=t[0]-.6)&(tt<=t[-1]+.6)); x,y=((np.asarray(d['longitude'][:],float)+180)%360-180),np.asarray(d['latitude'][:],float)
        if len(k)>10:
            cx,cy,ca=at(lon,C),at(lat,C),at(ang,C); pt=[(cy-y[0])/(y[1]-y[0]),(cx-x[0])/(x[1]-x[0])]; Z=np.stack([[map_coordinates(np.ma.filled(d[n][z].astype(float),0.),pt,order=1,mode='nearest') for n in('ugos','vgos')] for z in k]); ug=Z[:,0]*np.cos(ca)+Z[:,1]*np.sin(ca); vg=-Z[:,0]*np.sin(ca)+Z[:,1]*np.cos(ca)
            Ea=fill(edge(ug*T2[None,:,None,0]+vg*T2[None,:,None,1],s)); aa=anomaly(Ea,tt[k]); out.update(alt_t=tt[k],alt_edge=Ea); print('\nALTIMETRY, same measure (daily, about 100 km smooth, so it shows smaller and fewer meanders)')
            for nm,j in st:
                if np.isfinite(Ea[0,j]): print(f'{nm:10s} edge {Ea[:,j].mean():4.0f} km, rms {aa[:,j].std():4.1f} km, crests >5 km: {len(crests(aa[:,j],tt[k],5))}')
    np.savez_compressed(o.out,**{k:(v.astype('f4') if isinstance(v,np.ndarray) and v.dtype=='f8' and k not in('t','alt_t') else v) for k,v in out.items()}); print(f'\nwrote {o.out} ({os.path.getsize(o.out)/1e6:.1f} MB)\nMEANDERS DONE')
if __name__=='__main__': main()
