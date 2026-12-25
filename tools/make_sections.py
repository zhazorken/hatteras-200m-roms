#!/usr/bin/env python3
"""Adds full-depth sections to the 30-minute edge output of a case: along isobaths and across the shelf.
  python make_sections.py CASE [--iso 30,50,100,200] [--cross 8] [--period 1800]
Also saved: a 16 km line across the slope through each PEACH mooring (tools/peach_sites.csv; names morA1, morP7, ...: u = toward deep water) and the
repeated Spray glider track of Todd 2020 (glider: from the shelf at 37N offshore, then south to the Cape; on the southward leg v = offshore flow).
Run it on a built case, before submitting. It changes only CASE/input/edata.nc and writes CASE/input/sections.nc. It can be repeated.
Isobath sections run with shallow water on the left: v is then the flow ONTO the shelf, u the flow along it (toward Cape Hatteras from the south).
Cross-shelf sections run offshore: u is the offshore flow, v the flow along the shelf, positive toward the northeast.
After the run: tools/join_sections.py CASE"""
import sys,json,os,argparse,numpy as np
from netCDF4 import Dataset
from scipy.ndimage import gaussian_filter,gaussian_filter1d,map_coordinates
GLIDER=[(-74.863,36.929),(-74.545,36.882),(-74.651,36.407),(-74.681,35.673)]      # read from Seim et al. 2022, Fig. 3
def contour(h,c):
    """longest line h=c, as (x,y) in grid indices"""
    n1,n2=h.shape; s=h>c; nb={}; pt={}
    def edge(k,j,i):
        if (k,j,i) not in pt: a,b=(h[j,i],h[j,i+1]) if k==0 else (h[j,i],h[j+1,i]); f=(c-a)/(b-a); pt[k,j,i]=(i+f,j) if k==0 else (i,j+f)
        return k,j,i
    J,I=np.where((s[:-1,:-1]!=s[:-1,1:])|(s[:-1,:-1]!=s[1:,:-1])|(s[:-1,:-1]!=s[1:,1:]))
    for j,i in zip(J.tolist(),I.tolist()):
        e=[edge(*q) for q,on in (((0,j,i),s[j,i]!=s[j,i+1]),((1,j,i+1),s[j,i+1]!=s[j+1,i+1]),((0,j+1,i),s[j+1,i]!=s[j+1,i+1]),((1,j,i),s[j,i]!=s[j+1,i])) if on]
        P=[(e[0],e[1])] if len(e)==2 else [(e[0],e[1]),(e[2],e[3])] if s[j,i]!=(h[j:j+2,i:i+2].mean()>c) else [(e[0],e[3]),(e[1],e[2])]
        for a,b in P: nb.setdefault(a,[]).append(b); nb.setdefault(b,[]).append(a)
    best=[]; seen=set()
    for st in sorted(nb,key=lambda k:len(nb[k])):        # open ends first
        if st in seen: continue
        L=[st]; seen.add(st)
        while True:
            q=[k for k in nb[L[-1]] if k not in seen]
            if not q: break
            L.append(q[0]); seen.add(q[0])
        if len(L)>len(best): best=L
    return np.array([pt[k] for k in best])
def main():
    a=argparse.ArgumentParser(); a.add_argument('case'); a.add_argument('--iso',default='30,50,100,200'); a.add_argument('--cross',type=int,default=8); a.add_argument('--sites',default=os.path.join(os.path.dirname(os.path.abspath(__file__)),'peach_sites.csv'),help='empty = no moorings, no glider track'); a.add_argument('--period',type=float,default=1800.); o=a.parse_args()
    C=o.case.rstrip('/'); c=json.load(open(C+'/case.json')); L,M=c['L'],c['M']; px,py=c['tiles']; ed=f'{C}/input/edata.nc'
    if 'extract' not in c['features']: raise SystemExit('this case was built without edge output (feature "extract"): build it again with it')
    g=Dataset(C+'/input/grd.nc'); G=lambda n:np.asarray(g[n][:],float); h,m,lon,lat=G('h'),G('mask_rho')>0,(G('lon_rho')+180)%360-180,G('lat_rho'); dx=1/np.sqrt(G('pm')*G('pn')).mean()
    at=lambda A,p,o_=1:map_coordinates(A,[p[:,1],p[:,0]],order=o_,mode='nearest')
    hs=gaussian_filter(np.where(m,h,0.),max(3000./dx,1.)); inside=lambda p:(p[:,0]>=3)&(p[:,0]<=L-2)&(p[:,1]>=3)&(p[:,1]<=M-2)
    # a point is kept when all model points around it are water
    w=m.copy()
    for d in((0,1),(1,0),(1,1),(0,-1),(-1,0),(-1,-1),(1,-1),(-1,1)): w&=np.roll(m,d,(0,1))
    wet=lambda p:w[np.floor(p[:,1]+.5).astype(int),np.floor(p[:,0]+.5).astype(int)]
    def even(p,ds=1.): s=np.r_[0,np.cumsum(np.hypot(*np.diff(p,axis=0).T))]; q=np.arange(0,s[-1],ds); return np.c_[np.interp(q,s,p[:,0]),np.interp(q,s,p[:,1])]
    def heading(p,sm): x,y=[gaussian_filter1d(at(A,p),sm,mode='nearest') if sm else at(A,p) for A in(lon,lat)]; return np.arctan2(np.gradient(y),np.gradient(x)*np.cos(np.radians(y)))
    S={}; ref=None
    for z in [float(x) for x in o.iso.split(',') if x]:
        p=contour(hs,z)
        if len(p)<20: print(f'  no {z:g} m isobath here'); continue
        p=even(np.c_[gaussian_filter1d(p[:,0],2,mode='nearest'),gaussian_filter1d(p[:,1],2,mode='nearest')]); p=p[inside(p)]
        t=np.gradient(p,axis=0); r=p+np.c_[t[:,1],-t[:,0]]*3
        if np.median(at(hs,r)-at(hs,p))<0: p=p[::-1]     # deep water on the right
        S[f'iso{z:03.0f}']=(p,heading(p,3))
        if ref is None or abs(z-100)<abs(ref[0]-100): ref=(z,p)
    if o.cross and ref is not None:
        p=ref[1]; q=np.c_[gaussian_filter1d(p[:,0],15000/dx,mode='nearest'),gaussian_filter1d(p[:,1],15000/dx,mode='nearest')]; t=np.gradient(q,axis=0); t/=np.hypot(*t.T)[:,None]; n=np.c_[t[:,1],-t[:,0]]
        for k,i in enumerate(np.linspace(0,len(p)-1,o.cross+2)[1:-1].astype(int)):
            s=np.arange(-120e3/dx,100e3/dx); l=p[i]+s[:,None]*n[i]; ok=inside(l); ok[ok]&=m[np.round(l[ok,1]).astype(int),np.round(l[ok,0]).astype(int)]; i0=int(np.argmin(abs(s))); lo=hi=i0
            while lo>0 and ok[lo-1]: lo-=1
            while hi<len(s)-1 and ok[hi+1] and at(hs,l[hi+1:hi+2])[0]<2500: hi+=1
            if hi-lo>10: l=l[lo:hi+1]; S[f'crs{k+1:02d}']=(l,heading(l,0))
    def index(x,y):                                     # lon,lat -> grid position; None outside
        c=np.cos(np.radians(y)); r=np.hypot((lon-x)*c,lat-y); j,i=np.unravel_index(r.argmin(),r.shape); q=np.array([[float(i),float(j)]])
        if not 2<i<L-1 or not 2<j<M-1: return None
        for _ in range(3): F=lambda d:np.array([at(lon,q+d)[0],at(lat,q+d)[0]]); J=np.c_[F([[.5,0]])-F([[-.5,0]]),F([[0,.5]])-F([[0,-.5]])]; q=q+np.linalg.solve(J,np.array([x,y])-F(0))
        return q[0]
    if o.sites:
        for r in [l.split(',') for l in open(o.sites) if l.strip() and l[0]!='#']:
            q=index(float(r[1]),float(r[2]))
            if q is None: print(f'  {r[0]}: outside this grid'); continue
            e=3000/dx; g=np.array([at(hs,q[None]+[[e,0]])[0]-at(hs,q[None]-[[e,0]])[0],at(hs,q[None]+[[0,e]])[0]-at(hs,q[None]-[[0,e]])[0]]); n=int(round(8000/dx)); l=q+np.arange(-n,n+1)[:,None]*g/np.hypot(*g); l=l[inside(l)]
            S['mor'+r[0].strip()]=(l,heading(l,0))
        z=np.array(GLIDER); s=np.r_[0,np.cumsum(np.hypot(*(np.diff(z,axis=0)*[.81,1]).T))]; w_=np.arange(0,s[-1],.02); q=[index(*k) for k in np.c_[np.interp(w_,s,z[:,0]),np.interp(w_,s,z[:,1])]]; q=[k for k in q if k is not None]
        if len(q)>5: l=even(np.array(q)); l=l[inside(l)]; S['glider']=(l,heading(l,2000/dx))
        else: print('  glider track not inside this grid')
    def tile(x,n,np_): N=-(-n//np_); off=(np_*N-n)//2; return np.floor((x+off)/N).astype(int)       # as in roms_mpi.F
    keep={}
    if os.path.exists(ed):
        with Dataset(ed) as d: keep={k:(np.asarray(v[:]),{q:v.getncattr(q) for q in v.ncattrs()},v.dimensions) for k,v in d.variables.items() if k[:3] not in('iso','crs','mor','gli')}
    nobj=len(keep); d=Dataset(ed+'.new','w',format='NETCDF3_64BIT_OFFSET'); d.createDimension('two',2); d.createDimension('three',3); mt=Dataset(C+'/input/sections.nc','w'); mt.period=o.period
    for k,(x,at_,dm) in keep.items():
        for n,s in zip(dm,x.shape):
            if n not in d.dimensions: d.createDimension(n,s)
        v=d.createVariable(k,x.dtype,dm); v.setncatts(at_); v[:]=x
    for name,(p,an) in S.items():
        ok=wet(p); X,Y=p[:,0]-.5,p[:,1]-.5; T=tile(X,L,px)*10000+tile(Y,M,py); T[~ok]=-1; b=np.r_[0,np.flatnonzero(np.diff(T))+1,len(T)]; seg=0; pieces=np.full(len(p),-1); 
        for i0,i1 in zip(b[:-1],b[1:]):                 # one object per processor crossed: the model needs unbroken runs of points
            if T[i0]<0: continue
            seg+=1; nm=f'{name}_{seg:03d}_p'; d.createDimension(nm,i1-i0); v=d.createVariable(nm,'f8',('three',nm)); v[:]=np.array([X[i0:i1],Y[i0:i1],an[i0:i1]]); v.output_vars='zeta, temp, salt, ubar, vbar, u, v'; v.output_period=o.period; pieces[i0:i1]=seg; nobj+=1
        km=np.r_[0,np.cumsum(np.hypot(*np.diff(p,axis=0).T))]*dx/1000; mt.createDimension(name,len(p))
        for n,x in dict(lon=at(lon,p),lat=at(lat,p),h=at(h,p),angle=an,km=km,x=p[:,0],y=p[:,1],segment=pieces).items(): mt.createVariable(f'{name}_{n}','f8',(name,))[:]=x
        print(f'  {name}: {len(p)} points, {km[-1]:.0f} km, {at(lon,p)[0]:.2f},{at(lat,p)[0]:.2f} to {at(lon,p)[-1]:.2f},{at(lat,p)[-1]:.2f}, depth {at(h,p)[ok].min():.0f}-{at(h,p)[ok].max():.0f} m, {(~ok).sum()} dry points skipped')
    d.close(); mt.close()
    if nobj>999: os.remove(ed+'.new'); raise SystemExit(f'{nobj} pieces, the model takes 999: ask for fewer sections')
    os.replace(ed+'.new',ed); n=sum(len(p) for p,_ in S.values()); print(f'{len(S)} sections, {n} points, {nobj} objects in {ed}; about {n*c["N"]*4*8*c["steps"]*c["dt"]/o.period/1e9:.0f} GB of output')
if __name__=='__main__': main()
