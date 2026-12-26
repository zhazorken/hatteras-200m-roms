#!/usr/bin/env python3
"""Rivers for a grid that is already split.   python add_rivers.py GRID.nc 'GRID_PIECES.*.nc' OUT_DIR 2018-04-22 2018-06-24 [--glorys 'glorys_*.nc'] [--csv rivers_2018.csv]
  python add_rivers.py GRID.nc --nest OUT.nc --tiles 16x24 2018-05-01 2018-06-13 [--glorys ...]     for the 600 m and 200 m grids: one file with river_index and river_fraction
Nests take only the rivers whose mouth is at least --inside km (8) within the grid. The others reach it through its edges, from the parent run: adding them too would count them twice.
Flow: Dai and Trenberth monthly values placed at mid-month (rivers_2018.csv). Each river enters through 2 to 6 land cells of the coast nearest its mouth, shared equally.
Writes OUT_DIR/<pieces> with river_flux (river number + share, as river_frc.F reads it) and OUT_DIR/rivers.nc (volume, temperature, salinity).
Salinity 1. Temperature: sea surface of GLORYS nearest the mouth, day by day (15 C without --glorys). Rivers whose mouth is over 30 km from water in the grid are left out.
ROMS passes river flow only inside one processor's tile: a land cell on a tile's last row or column whose water lies in the next tile would lose it, so such cells are not used."""
import sys,glob,os,shutil,argparse,datetime as dt,numpy as np
from netCDF4 import Dataset,num2date
REF=dt.datetime(2000,1,1); day=lambda s:(dt.datetime.fromisoformat(s)-REF).days
def last_cells(L,n):                                      # last own cell of every tile but the final one, along a side of L points (edge points included), as partit cuts it
    q=L-2; s=(q+n-1)//n; off=(n*s-q)//2; z=np.zeros(L,bool)
    for k in range(1,n): z[min(max(k*s-off,0),q)]=1
    return z
def place(lon,lat,mask,ends,R,width=1.,far=30.):                   # -> river number (1..), share, and a report
    w=mask>0; M,X=w.shape; Q=np.zeros((M,X)); I=np.zeros((M,X),int); up,dn,ri,le=[np.zeros_like(w) for _ in range(4)]; up[:-1]=w[1:]; dn[1:]=w[:-1]; ri[:,:-1]=w[:,1:]; le[:,1:]=w[:,:-1]
    ok=~w&(up|dn|ri|le); ok[[0,1,-2,-1]]=0; ok[:,[0,1,-2,-1]]=0; ok&=~(up&ends[0][:,None])&~(ri&ends[1][None]); used=[]; rep=[]
    for r in R:
        km=np.hypot((lon-r['lon'])*np.cos(np.radians(r['lat'])),lat-r['lat'])*111.2; c=np.where(ok&(I==0),km,1e9); j,i=np.unravel_index(c.argmin(),c.shape)
        if c[j,i]>far: rep.append((r,None,c[j,i])); continue
        n=int(np.clip(np.ceil(max(r['flow'])/400*width),2,6*width)); used.append(r); k=len(used); near=np.where(ok&(I==0),np.hypot(np.arange(M)[:,None]-j,np.arange(X)[None]-i),1e9); C=[np.unravel_index(q,near.shape) for q in np.argsort(near,axis=None)[:n]]
        C=[q for q in C if near[q]<12*width]
        for q in C: I[q]=k; Q[q]=1./len(C)
        rep.append((r,C,km[j,i]))
    return I,Q,used,rep
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
    a('grid'); a('pieces',nargs='?'); a('out',nargs='?'); a('start'); a('end'); a('--nest'); a('--tiles'); a('--inside',type=float,default=8.); a('--glorys'); a('--csv',default=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','rivers_2018.csv')); o=p.parse_args()
    R=[]
    for l in open(o.csv):
        if l[0]=='#' or l.startswith('river,'): continue
        q=l.rstrip('\n').split(','); R.append(dict(name=q[0],lon=float(q[1]),lat=float(q[2]),entry=q[3],flow=[float(x) for x in q[4:16]]))
    g=Dataset(o.grid); lon=(np.asarray(g['lon_rho'][:],float)+180)%360-180; lat,mask,h,pm=[np.asarray(g[k][:],float) for k in('lat_rho','mask_rho','h','pm')]; M,X=mask.shape; ends=[np.zeros(M,bool),np.zeros(X,bool)]; T=[]
    if o.nest:
        nx,ny=map(int,o.tiles.split('x')); ends=[last_cells(M,ny),last_cells(X,nx)]; e=np.minimum.reduce([np.arange(M)[:,None]+0*mask,np.arange(X)[None]+0*mask,M-1-np.arange(M)[:,None]+0*mask,X-1-np.arange(X)[None]+0*mask])*1e-3/np.median(pm); K=[]
        for r in R:
            km=np.hypot((lon-r['lon'])*np.cos(np.radians(r['lat'])),lat-r['lat'])*111.2; q=np.unravel_index(km.argmin(),km.shape)
            if km[q]<2 and e[q]>=o.inside: K.append(r)
        print('rivers inside this grid: '+(', '.join(r['name'] for r in K) or 'none')+'. The rest come in through its edges.'); R=K
        if not R: print('NRIV 0'); return
    else:
        F=sorted(glob.glob(o.pieces))
        if not F: raise SystemExit(f'STOP: no pieces match {o.pieces}')
        for f in F:
            d=Dataset(f); q=[int(x) for x in np.atleast_1d(d.partition)]; j,i=q[3]-1,q[2]-1; b,c=len(d.dimensions['eta_rho']),len(d.dimensions['xi_rho']); T.append((f,j,i,b,c)); d.close()
            if j+b<M: ends[0][j+b-1]=1
            if i+c<X: ends[1][i+c-1]=1
    I,Q,U,rep=place(lon,lat,mask,ends,R,max(1.,2000*np.median(pm))); t0,t1=day(o.start),day(o.end); t=np.arange(t0-2,t1+3.); mid=np.array([((dt.datetime(2018,m,1)-REF).days+(dt.datetime(2018+(m==12),m%12+1,1)-REF).days)/2 for m in range(1,13)])
    if t[0]<mid[0] or t[-1]>mid[-1]: raise SystemExit('STOP: the river table covers mid-January to mid-December 2018 only')
    V=np.array([np.interp(t,mid,r['flow']) for r in U]).T; S=np.full(V.shape,15.)
    if o.glorys:
        G={}; W=None
        for f in sorted(glob.glob(o.glorys)):
            d=Dataset(f); x,y=(np.asarray(d['longitude'][:],float)+180)%360-180,np.asarray(d['latitude'][:],float); tt=d['time']
            for k,u in enumerate(num2date(tt[:],tt.units,getattr(tt,'calendar','standard'))):
                s=np.ma.filled(d['thetao'][k,0].astype(float),np.nan)
                if W is None: Y,Z=np.meshgrid(y,x,indexing='ij'); W=[np.unravel_index(np.where(np.isfinite(s),np.hypot((Z-r['lon'])*np.cos(np.radians(r['lat'])),Y-r['lat']),1e9).argmin(),s.shape) for r in U]
                G[(dt.datetime(*u.timetuple()[:3])-REF).days+.5]=[s[q] for q in W]
        if not G: raise SystemExit(f'STOP: no files match {o.glorys}')
        k=np.array(sorted(G)); A=np.array([G[q] for q in k]); S=np.array([np.interp(t,k,A[:,n]) for n in range(len(U))]).T
    if not o.nest: os.makedirs(o.out,exist_ok=True)
    d=Dataset(o.nest or o.out+'/rivers.nc','w',format='NETCDF3_64BIT_OFFSET')
    for k,n in dict(river_time=None,nriver=len(U),ntracers=2).items(): d.createDimension(k,n)
    v=d.createVariable('river_time','f8',('river_time',)); v.units='days'; v[:]=t; d.createVariable('river_volume','f8',('river_time','nriver'))[:]=V; v=d.createVariable('river_tracer','f8',('river_time','ntracers','nriver')); v[:]=np.stack([S,np.ones_like(S)],1); d.rivers=', '.join(r['name'] for r in U)
    if o.nest:
        d.createDimension('eta_rho',M); d.createDimension('xi_rho',X); d.createVariable('river_index','f8',('eta_rho','xi_rho'))[:]=I; d.createVariable('river_fraction','f8',('eta_rho','xi_rho'))[:]=Q
    d.close()
    f2=np.where(I>0,I+Q,0.); n=0
    for f,j,i,b,c in T:
        z=os.path.join(o.out,os.path.basename(f)); shutil.copyfile(os.path.realpath(f),z)
        with Dataset(z,'a') as d:
            v=d['river_flux'] if 'river_flux' in d.variables else d.createVariable('river_flux','f8',('eta_rho','xi_rho')); v[:]=f2[j:j+b,i:i+c]
    print('river          flow at start, end (m3/s)  temperature  cells  km from mouth  depth beside  where'); k=0
    for r,C,km in rep:
        if C is None: print(f"{r['name']:<14} left out: nearest water in this grid is {km:.0f} km away"); continue
        w=[(j+a,i+b) for j,i in C for a,b in((1,0),(-1,0),(0,1),(0,-1)) if mask[j+a,i+b]>0]; H=[h[q] for q in w]; print(f"{r['name']:<14} {V[2,k]:8.0f} {V[-3,k]:8.0f}            {S[2,k]:5.1f} {S[-3,k]:5.1f}   {len(C):3d}  {km:8.0f}       {min(H):5.1f} to {max(H):4.1f} m  {lon[C[0]]:.2f} {lat[C[0]]:.2f}  {r['entry']}"); k+=1
    print(f'{len(U)} rivers, together {V[2].sum():.0f} m3/s at the start and {V[-3].sum():.0f} at the end. '+(o.nest if o.nest else f'{len(T)} grid pieces written')); print(f'NRIV {len(U)}')
if __name__=='__main__': main()
