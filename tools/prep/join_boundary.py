#!/usr/bin/env python3
"""Join extract_data pieces into a UCLA-ROMS boundary file (time in days). Replaces extract_data_join, which crashes with gfortran.
  python join_boundary.py SETNAME OUT.nc root_ext.*.nc [--days FIRST LAST]
SETNAME is for example grid200. --days keeps records from FIRST to LAST (days since 2000), plus one on each side.
One variable is held in memory at a time. Time is the record dimension and all variables are defined before any is written. Otherwise netCDF moves the whole file each time a variable is added (18 times its size in all)."""
import sys,os,re,time,numpy as np
from multiprocessing import Pool
from collections import defaultdict
from netCDF4 import Dataset
def head(f):       # what one piece holds, without its data
    with Dataset(f) as d:
        if st+'_time' not in d.variables: return None
        t=np.array(d[st+'_time'][:]); return f,t,{k:float(getattr(d,k)) for k in('theta_s','theta_b','hc') if hasattr(d,k)},[(n,int(v.start)-1,v.shape[-1],int(v.dsize),v.shape[1:-1]) for n,v in d.variables.items() if n.startswith(st+'_') and n!=st+'_time']
def part(q):
    f,n,r0,r1=q
    with Dataset(f) as d: return np.ma.filled(d[n][r0:r1+1],np.nan)
def near(F,lim):   # the date in a file's name is when it was opened. Files wholly outside the days wanted need not be opened. One more on each side, to be safe
    D={f:re.search(r'\.(\d{14})\.\d+\.nc$',f) for f in F}
    if not lim or not all(D.values()): return F
    day=lambda q:np.datetime64(f'{q[:4]}-{q[4:6]}-{q[6:8]}T{q[8:10]}:{q[10:12]}:{q[12:]}'); S=sorted({m[1] for m in D.values()}); x=np.array([(day(q)-np.datetime64('2000-01-01'))/np.timedelta64(1,'D') for q in S])
    a=max(np.searchsorted(x,lim[0],'right')-2,0); b=np.searchsorted(x,lim[1],'right')+1; K=set(S[a:b]); return [f for f in F if D[f][1] in K]
a=sys.argv[1:]; lim=None
if '--days' in a: k=a.index('--days'); lim=float(a[k+1]),float(a[k+2]); del a[k:k+3]
st,out=a[:2]; P=defaultdict(list); A={}; T=defaultdict(set)
F=sorted(a[2:]); F,nf=near(F,lim),len(F); t0=time.time(); pool=Pool(min(16,int(os.environ.get('SLURM_CPUS_PER_TASK') or os.cpu_count() or 1))); print(f'{len(F)} of {nf} files cover these days',flush=True)
for r in pool.imap(head,F,8):
    if r:
        f,t,g,L=r; A=A or g
        for n,i,c,ds,sh in L: k=n[len(st)+1:]; P[k].append((f,n,i,c,ds,sh,t)); T[k].update(t.tolist())
print(f'files listed, {(time.time()-t0)/60:.1f} min',flush=True)
if not P: raise SystemExit(f'no data for {st} in these files')
times=sorted(next(iter(T.values())))
for k in T: assert sorted(T[k])==times,f'{k}: its records differ from those of the other variables'
times=np.array(times)
if lim:
    i0=max(np.searchsorted(times,lim[0]*86400+1,'right')-2,0); i1=min(np.searchsorted(times,lim[1]*86400-1)+2,len(times)); times=times[i0:i1]
    if not len(times): raise SystemExit('no records in that range of days')
gaps=np.diff(times); 
if len(gaps) and gaps.max()>1.5*np.median(gaps): print('WARNING: a gap of %.0f min after day %.3f'%(gaps.max()/60,times[gaps.argmax()]/86400))
o=Dataset(out,'w',format='NETCDF3_64BIT_OFFSET'); o.set_fill_off(); o.setncatts(A); o.padding=' '*4000; o.createDimension('bry_time',None); V={}      # levels of the PARENT: see edge_levels.py. padding: room for attributes added later
for k,L in P.items():
    b=k.split('_')[-1]; w=b in('west','east'); h={'u':'eta_rho' if w else 'xi_u','v':'eta_v' if w else 'xi_rho'}.get(k[0],'eta_rho' if w else 'xi_rho'); v3=len(L[0][5])==1
    for n,s in ((h,L[0][4]),)+((('s_rho',L[0][5][0]),) if v3 else ()):
        if n not in o.dimensions: o.createDimension(n,s)
    V[k]=o.createVariable(k,'f8',('bry_time',)+(('s_rho',) if v3 else ())+(h,))
q=o.createVariable('bry_time','f8',('bry_time',)); q.units='days'; q[:]=times/86400
for k,L in P.items():
    x=np.full((len(times),)+L[0][5]+(L[0][4],),np.nan)
    J=[]
    for f,n,s,c,_,_,t in L:
        j=np.searchsorted(times,t); ok=(j<len(times)); ok[ok]=times[j[ok]]==t[ok]
        if ok.any(): r=np.flatnonzero(ok); J.append(((f,n,int(r[0]),int(r[-1])),j[r],r-r[0],s,c))
    for y,(_,j,r,s,c) in zip(pool.imap(part,[q[0] for q in J],4),J): x[j,...,s:s+c]=y[r]
    # Child points where the parent is all land arrive as NaN. Tracers and zeta: copy the nearest valid point along the side. Velocities: 0.
    bad=np.isnan(x).all(axis=tuple(range(x.ndim-1))); gap=int(bad.sum())
    if gap and k.split('_')[0] not in('u','v','ubar','vbar','up','vp') and not bad.all():
        ok=np.flatnonzero(~bad); x=x[...,ok[np.abs(np.arange(x.shape[-1])[:,None]-ok).argmin(1)]]
    left=int(np.isnan(x).sum()); np.nan_to_num(x,copy=False)
    V[k][:]=x; print(f'  {k} written, {(time.time()-t0)/60:.1f} min',flush=True)
    if gap: print('  %s: %d points on parent land, %s'%(k,gap,'filled from the nearest wet point' if left==0 else 'set to 0'))
print(out,len(times),'records, every %.0f min,'%(np.median(gaps)/60 if len(gaps) else 0),len(P),'variables'); o.close()
