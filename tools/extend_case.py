#!/usr/bin/env python3
"""Makes the case that continues a finished run from its last restart file (an exact restart: two records one step apart).
  python extend_case.py OLD NEW END        END = YYYY-MM-DD, the run ends at 00:00 of that day (or a number of days since 2000)
OLD is only read. NEW gets the same executable, options, grid and edge or section request. It prints the first and last day."""
import sys,os,re,glob,json,shutil,datetime as dt,numpy as np
from netCDF4 import Dataset
A,X,e=sys.argv[1].rstrip('/'),sys.argv[2].rstrip('/'),sys.argv[3]; end=(dt.date.fromisoformat(e)-dt.date(2000,1,1)).days if '-' in e else float(e)
def die(s): raise SystemExit('STOP: '+s)
if os.path.isdir(X+'/out') and os.listdir(X+'/out'): die(f'{X}/out holds output. Move it away first.')
t=open(A+'/case.in').read(); m=re.search(r'(NTIMES[^\n]*\n\s*)(\d+)(\s+)([\d.]+)',t); step=float(m[4]); ini=re.search(r'initial:[^\n]*\n\s*\d+\s*\n\s*(\S+)\.nc',t)[1]; np_=int(re.search(r'-n (\d+) \./roms',open(A+'/run.sl').read())[1])
S=sorted({f.split('.')[-3] for f in glob.glob(A+'/out/*_rst.*.nc') if re.search(r'\.\d{14}\.\d+\.nc$',f)}); best=None
for s in S[::-1]:                                       # the newest complete one
    P=sorted(f for f in glob.glob(f'{A}/out/*_rst.{s}.*.nc') if re.search(r'\.\d{14}\.\d+\.nc$',f))
    if len(P)!=np_: print(f'restart {s}: {len(P)} of {np_} pieces, skipped'); continue
    T=[np.asarray(Dataset(f)['ocean_time'][:],float) for f in P[::max(1,np_//16)]]
    if all(len(q)==2 and abs(q[1]-q[0]-step)<1e-3 for q in T): best=(s,P,T[0][1]/86400); break
    print(f'restart {s}: does not hold two records one step apart, skipped')
if not best: die('no usable restart file (*_rst.*) in '+A+'/out')
s,P,t0=best; n=round((end-t0)*86400/step)
if n<1: die(f'the restart is from day {t0:.3f}, already past the end asked for ({end})')
shutil.rmtree(X,ignore_errors=True); os.makedirs(X+'/input'); os.makedirs(X+'/out')
for f in glob.glob(A+'/*'):
    if os.path.isfile(f) and not f.endswith(('.out','.log')): shutil.copy2(f,X)
for f in glob.glob(A+'/input/*'):
    b=os.path.basename(f)
    if not b.startswith(os.path.basename(ini)+'.') and not b.startswith(('bry.','frc.','ini.')): os.symlink(os.path.realpath(f),f'{X}/input/{b}')
for f in P: os.symlink(os.path.abspath(f),f"{X}/{ini}.{f.split('.')[-2]}.nc")
t=t[:m.start(2)]+str(n)+t[m.end(2):]; t=re.sub(r'(initial:[^\n]*\n\s*)\d+',r'\g<1>2',t); open(X+'/case.in','w').write(t)
if os.path.exists(X+'/case.json'): c=json.load(open(X+'/case.json')); c.update(steps=n,ini_rec=2); json.dump(c,open(X+'/case.json','w'),indent=1)
print(f'{X}: continues from restart {s} (day {t0:.4f}), {n} steps, to day {end}',file=sys.stderr); print(f'{t0:.6f} {end}')
