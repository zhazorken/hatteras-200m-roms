#!/usr/bin/env python3
"""Checks for the 2 km rerun.
  python check_2km.py CASE GRID_2KM.nc --days N       before the run: grid pieces equal the grid the nests use, inputs cover the run
  python check_2km.py CASE --test [--old rnd.nc]      after test.sl: did it end, are the edge data complete and equal to the surface output
  python check_2km.py CASE --done [--old rnd.nc]      after run.sl. --old compares with an hourly surface file of the August 2025 run"""
import sys,os,re,glob,numpy as np
from netCDF4 import Dataset
a=sys.argv[1:]; C=a.pop(0); bad=[]; E=lambda s:(bad.append(s),print('PROBLEM ',s)); opt=lambda k:a[a.index(k)+1] if k in a else None
def end():
    print(('NOT READY' if '--days' in a else 'FAILED') if bad else 'READY' if '--days' in a else 'PASS'); sys.exit(bool(bad))
tn=lambda d:next((k for k in('ocean_time','bry_time','time') if k in d.variables),None)
if '--days' in a:
    n=float(opt('--days')); G=Dataset(a[0]); txt=open(C+'/case.in').read(); g=re.search(r'input/(\S*grid\S*)\.nc',txt)[1]
    P=sorted(glob.glob(f'{C}/input/{g}.*.nc')); full={k:np.asarray(G[k][:]) for k in('h','mask_rho','pm','lon_rho')}; tot=0; w={k:0. for k in full}
    for f in P:
        d=Dataset(f); q=[int(x) for x in np.atleast_1d(d.partition)]; i,j=q[2]-1,q[3]-1     # processor, processors, first column, first row
        for k in full:
            x=np.asarray(d[k][:]); y=full[k][j:j+x.shape[0],i:i+x.shape[1]]; m=full['mask_rho'][j:j+x.shape[0],i:i+x.shape[1]]>0
            if y.shape!=x.shape: E(f'{f}: does not fit in {a[0]}'); end()
            z=abs(x-y); z=z[m] if k=='h' else z; w[k]=max(w[k],float(z.max()) if z.size else 0.)
        tot+=x.size
    print(f'grid: {len(P)} pieces, {tot} points of {full["h"].size}; largest difference from {os.path.basename(a[0])}: '+', '.join(f'{k} {v:.3g}' for k,v in w.items()))
    if tot!=full['h'].size: E('the grid pieces do not cover the grid')
    if w['h']>.01 or w['mask_rho']>0 or w['lon_rho']>1e-4: E(f'the 2 km run uses another grid than GRID_2KM={a[0]}: tell Claude, the nests must use the same depths')
    ini=re.search(r'input/(\S*ini\S*)\.nc',txt)[1]; d=Dataset(sorted(glob.glob(f'{C}/input/{ini}.*.nc'))[0]); t0=float(np.asarray(d[tn(d)][0]))/86400; print(f'start: day {t0:.3f} since 2000 (22 April 2018 is 6686)')
    if abs(t0-6686)>.51: E('the start file is not from 22 April 2018')
    tuned=os.path.exists(C+'/sponge_tune.opt') and re.search(r'ub_tune\s*=\s*\.true\.',open(C+'/sponge_tune.opt').read())
    for kind,v in(('frc','uwnd'),('frc','swrad'),('bry','temp_'),('bry','zeta_')):
        T=[]
        for b in re.findall(rf'input/(\S*{kind}\S*)\.nc',txt):
            for f in sorted(glob.glob(f'{C}/input/{b}.*.nc'))[::7]+sorted(glob.glob(f'{C}/input/{b}.*.nc')):
                d=Dataset(f); k=next((x for x in d.variables if x.startswith(v)),None)
                if k: break
            if not k:
                if not b.startswith('glorys_bry'): E(f'{b}: no {v}')          # the GLORYS case keeps slow and fast edge variables in two files
                continue
            tv=next((x for x in(d[k].dimensions[0],'bry_time','time','rad_time') if x in d.variables and ('rad' in x)==(v=='swrad' and 'rad_time' in d.variables)),None)
            t=np.asarray(d[tv][:],float); T+=list(t); print(f'  {b} {k}: day {t[0]:.3f} to {t[-1]:.3f}, every {np.median(np.diff(t))*1440:.0f} min')
        if not T: E(f'no {v} in the {kind} files')
        if T and (min(T)>t0+.001 or max(T)<t0+n): E(f'{kind} {v} covers day {min(T):.3f} to {max(T):.3f}, the run needs {t0:.3f} to {t0+n:.3f}')
        if T and np.diff(np.unique(T)).max()>1.01: E(f'{kind} {v}: a gap of {np.diff(np.unique(T)).max():.1f} days')
        if v=='temp_' and k and tuned and not any(x.startswith(('up_','vp_')) for x in d.variables): E('the edge files hold no up_/vp_ (pressure flux), which this case reads')
    end()
o='out_test' if '--test' in a else 'out'; job='test' if '--test' in a else 'run'; L=sorted(glob.glob(f'{C}/EC2K_{job}.*.out'),key=os.path.getmtime)
if not L: E('no job log yet'); end()
s=open(L[-1],errors='replace').read()
if 'MAIN: DONE' not in s: E(f'{L[-1]} has no "MAIN: DONE": the run stopped early. Its last lines:\n'+'\n'.join(s.splitlines()[-15:])); end()
if '### ERROR' in s or 'Cause of termination' in s: E(f'{L[-1]} ends with an error:\n'+'\n'.join(x for x in s.splitlines() if 'ERROR' in x)[:1500]); end()
ed=sorted(glob.glob(f'{C}/{o}/*_ext.*.nc')); V={}; T=set()
for f in ed:
    d=Dataset(f)
    for k,v in d.variables.items():
        if k.endswith('_time'): T.update(np.asarray(v[:]).tolist()); continue
        V.setdefault(k,[0,int(v.dsize),0.]); V[k][0]+=v.shape[-1]; x=np.ma.filled(np.ma.masked_invalid(v[-1]),0.); V[k][2]=max(V[k][2],float(abs(x).max()))
T=sorted(T); print(f'edge data: {len(ed)} files, {len(V)} variables, {len(T)} records'+(f' from day {T[0]/86400:.4f} to {T[-1]/86400:.4f}' if T else ''))
if len(V)!=28: E(f'expected 28 edge variables, found {len(V)}')
for k,(n,m,x) in V.items():
    if n<m: E(f'{k}: {n} of {m} points saved')
    if x==0 or x>1e3: E(f'{k}: largest value {x}')
if len(T)>1 and abs(np.diff(T)-1800).max()>1: E('edge records are not every 30 minutes')
R=sorted(glob.glob(f'{C}/{o}/*_rnd.*.nc')); steps=[float(q) for q in re.findall(r'(?m)^\s*\d+\s+\d+\.\d+\s+\S+\s+\S+\s+\S+\s+\S+\s+(\d+\.\d+)',s)]
def whole(files,var,rec):
    parts=[]; 
    for f in files:
        d=Dataset(f); q=[int(x) for x in np.atleast_1d(d.partition)]; D=d[var].dimensions; parts.append((max(q[2]-1-('xi_u' in D),0),max(q[3]-1-('eta_v' in D),0),   # u and v pieces after the first start one point earlier
            np.ma.filled(np.ma.masked_invalid(d[var][rec]),np.nan)))
    A=np.full((max(j+x.shape[0] for i,j,x in parts),max(i+x.shape[1] for i,j,x in parts)),np.nan)
    for i,j,x in parts: A[j:j+x.shape[0],i:i+x.shape[1]]=x
    return A
if R:
    first=[f for f in R if f.split('.')[-3]==R[0].split('.')[-3]]; t=np.asarray(Dataset(first[0])['ocean_time'][:]); S=whole(first,'t_surf',-1); ej=Dataset(f'{C}/input/edata.nc'); m=0.; n=0
    for f in ed:
        d=Dataset(f)
        for k in d.variables:
            z=re.match(r'(\w+?)_temp_(\w+)$',k)
            if not z: continue
            tt=np.asarray(d[z[1]+'_time'][:]); r=np.flatnonzero(abs(tt-t[-1])<1)
            if not len(r): continue
            v=d[k]; c=np.asarray(ej[f'{z[1]}_{z[2]}_r'][:],float)[:,int(v.start)-1:int(v.start)-1+v.shape[-1]]+.5; i,j=np.floor(c).astype(int); u,w=c-np.floor(c)
            B=(1-u)*(1-w)*S[j,i]+u*(1-w)*S[j,i+1]+(1-u)*w*S[j+1,i]+u*w*S[j+1,i+1]; e=np.asarray(v[r[0]])[-1]; ok=np.isfinite(B)&np.isfinite(e)&(S[j,i]*S[j,i+1]*S[j+1,i]*S[j+1,i+1]!=0); n+=ok.sum(); m=max(m,abs(B-e)[ok].max() if ok.any() else 0)
    print(f'surface temperature on the 600 m edges, edge data against hourly output: {n} points, largest difference {m:.1e} C')
    if n==0 or m>1e-3: E('the edge data do not match the surface output')
    old=opt('--old')
    if old:
        O=Dataset(old); to=np.asarray(O['ocean_time'][:]); hit=False
        for st in sorted({f.split('.')[-3] for f in R}):
            F=[f for f in R if f.split('.')[-3]==st]; tt=np.asarray(Dataset(F[0])['ocean_time'][:]); z=[(p,q) for p,x in enumerate(tt) for q,y in enumerate(to) if abs(x-y)<1]
            if z:
                p,q=z[0]; hit=True
                for v in('t_surf','u_surf'):
                    A=whole(F,v,p); B=np.ma.filled(np.ma.masked_invalid(O[v][q]),np.nan); k=np.isfinite(A)&np.isfinite(B)&(A!=0)&(B!=0); print(f'against the 2025 run, {v} at day {tt[p]/86400:.3f}: rms difference {np.sqrt(((A-B)[k]**2).mean()):.4g}, correlation {np.corrcoef(A[k],B[k])[0,1]:.5f}')
                break
        if not hit: print('no common time with',old)
end()
