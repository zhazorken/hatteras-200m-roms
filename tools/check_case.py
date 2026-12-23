#!/usr/bin/env python3
"""Check a case before submitting it.   python check_case.py CASE [--partition]
Looks for missing files and variables, wrong sizes, NaNs, impossible values, times that do not cover the run,
a time step that is too long, land that disagrees between files. --partition also splits the inputs per processor."""
import json,os,subprocess,sys,numpy as np
from netCDF4 import Dataset
HERE=os.path.dirname(os.path.abspath(__file__))
def main():
    if len(sys.argv)<2: print(__doc__); return
    os.chdir(sys.argv[1]); c=json.load(open('case.json')); on=set(c['features']); L,M,N=c['L'],c['M'],c['N']; bad=[]; warn=[]; E=bad.append; W=warn.append
    def op(f):
        if not os.path.exists(f): E(f'missing file {f}'); return None
        return Dataset(f)
    def rng(d,f,v,lo,hi,mask=None,recs=None):
        if v not in d.variables: E(f'{f}: no variable {v}'); return
        x=d[v]; idx=range(x.shape[0]) if x.ndim>2 else [Ellipsis]; idx=[idx[0],idx[len(idx)//2],idx[-1]] if len(idx)>3 else idx
        for k in idx:
            a=np.ma.filled(np.ma.asarray(x[k]).astype(float),np.nan)
            if mask is not None and a.shape[-2:]==mask.shape: a=a[...,mask]
            if not np.isfinite(a).all(): E(f'{f}: {v} has {int((~np.isfinite(a)).sum())} NaN or fill values on wet points'); return
            if a.size and (a.min()<lo or a.max()>hi): E(f'{f}: {v} runs {a.min():.4g} to {a.max():.4g}, expected {lo} to {hi} (units?)'); return
    def size(d,f,v,s):
        if v in d.variables and tuple(d[v].shape[-len(s):])!=tuple(s): E(f'{f}: {v} is {d[v].shape}, expected the last sizes to be {tuple(s)}')
    g=op(c['grid']); 
    if g is None: return done(bad,warn)
    R=(M+2,L+2); size(g,c['grid'],'h',R); h=np.asarray(g['h'][:],float); m=np.asarray(g['mask_rho'][:])>0; pm=np.asarray(g['pm'][:]); pn=np.asarray(g['pn'][:])
    if 'spherical' not in g.variables: E('grid: no variable "spherical", which ROMS needs')
    if not np.isfinite(h).all() or h.min()<=0: E('grid: depth must be positive everywhere')
    if abs(np.asarray(g['angle'][:])).max()>6.5: E('grid: angle looks like degrees, radians needed')
    r=max((abs(np.diff(h,axis=a))/(h.take(range(1,h.shape[a]),a)+h.take(range(h.shape[a]-1),a)))[(m.take(range(1,h.shape[a]),a)&m.take(range(h.shape[a]-1),a))].max() for a in(0,1))
    if r>.2: W(f'steepest slope number rx0 = {r:.2f}; above 0.2 expect false currents')
    lim=(.89/np.sqrt(9.81*h*(pm**2+pn**2)))[m].min(); d2=c['dt']/c['ndtfast']
    (E if d2>lim else W if d2>.85*lim else lambda s:None)(f'fast time step {d2:.2f} s against a limit near {lim:.2f} s: raise NDTFAST or lower dt')
    i=op(c['ini']); t0=None
    if i is not None:
        k=c['ini_rec']; tn='ocean_time' if 'ocean_time' in i.variables else 'time'
        if k>i[tn].shape[0]: E(f"{c['ini']}: asked for record {k} of {i[tn].shape[0]}")
        else: t0=float(i[tn][k-1])/86400
        for v,s in dict(zeta=R,temp=(N,)+R,salt=(N,)+R,u=(N,M+2,L+1),v=(N,M+1,L+2)).items():
            size(i,c['ini'],v,s)
            if v not in i.variables: E(f"{c['ini']}: no variable {v}")
        rng(i,c['ini'],'temp',-2.5,40,m); rng(i,c['ini'],'salt',0,42,m); rng(i,c['ini'],'zeta',-5,5,m)
        if 'temp' in i.variables and i['temp'].shape[-2:]==R:
            z=np.ma.filled(i['temp'][k-1][-1],0.)==0; q=int((z&m).sum()); 
            if q: E(f"{c['ini']}: {q} wet points have exactly 0 C at the surface (land mask mismatch?)")
        for a,x in zip(('theta_s','theta_b','hc'),c['theta']):
            if hasattr(i,a) and abs(float(getattr(i,a))-x)>1e-6: E(f"{c['ini']}: made with {a}={getattr(i,a)}, case uses {x}")
    t1=None if t0 is None else t0+c['steps']*c['dt']/86400
    if t0 is not None: print(f'run: day {t0:.3f} to {t1:.3f} since 2000-01-01, {c["steps"]} steps, features: {" ".join(sorted(on)) or "none"}')
    def cover(files,v,tn,what):
        """time coverage of variable v over a list of files"""
        T=[]
        for f in files:
            if os.path.exists(f):
                d=Dataset(f)
                if v in d.variables:
                    if tn not in d.variables:
                        if T: continue
                        E(f'{f}: no time variable {tn}'); return None
                    T+=list(np.atleast_1d(d[tn][:]).astype(float)); hit=f
        if not T: E(f'{what}: variable {v} is in none of {", ".join(files)}'); return None
        if (np.diff(T)<=0).any(): E(f'{what}: {tn} does not increase')
        if t0 is not None:
            if T[0]>1e5: E(f'{what}: {tn} looks like seconds, days needed')
            elif T[0]>t0+1e-9: E(f'{what}: starts at day {T[0]:.4f}, after the run starts ({t0:.4f})')
            elif T[-1]<t1-1e-9: E(f'{what}: ends at day {T[-1]:.4f}, before the run ends ({t1:.4f})')
        return hit
    for f in c['bry']+c['frc']: op(f)
    for f in c['bry']:
        if os.path.exists(f):
            q=Dataset(f)
            for a,x in zip(('theta_s','theta_b','hc'),c['theta']):
                if hasattr(q,a) and abs(float(getattr(q,a))-x)>1e-6: E(f'{f}: made on levels with {a}={getattr(q,a)}, case uses {x} (run prep/edge_levels.py)')
                if not hasattr(q,a): W(f'{f}: does not record its {a}; make sure its levels match the case')
    dyes=['gsdye','shelfdye'] if 'dye' in on else []
    for s in c['open']:
        s=s.lower(); e=m[:,0] if s=='west' else m[:,-1] if s=='east' else m[0] if s=='south' else m[-1]
        if not e.any(): W(f'{s} side is listed open but is all land')
        for v in ['zeta','ubar','vbar','u','v','temp','salt']+dyes:
            f=cover(c['bry'],f'{v}_{s}','bry_time',f'boundary {v}_{s}')
            if f and v in('temp','salt'):
                a=np.ma.filled(Dataset(f)[f'{v}_{s}'][0],np.nan)
                if a.shape[-1]!=e.size: E(f'{f}: {v}_{s} has {a.shape[-1]} points, grid side has {e.size}')
                elif a.shape[0]!=N: E(f'{f}: {v}_{s} has {a.shape[0]} levels, case has {N}')
                elif not np.isfinite(a[:,e]).all(): E(f'{f}: {v}_{s} has NaN on wet points')
                elif (a[:,e]==0).any(): E(f'{f}: {v}_{s} is exactly 0 on {int((a[:,e]==0).any(0).sum())} wet points (gap filled with zeros?)')
    for s,e in dict(west=m[:,0],east=m[:,-1],south=m[0],north=m[-1]).items():
        if e.any() and s.upper() not in c['open']: W(f'{s} side has water but is closed (use --open)')
    try:
        q=subprocess.run([sys.executable,HERE+'/prep/conserve_volume.py',c['grid'],c['bry'][0],'--check'],capture_output=True,text=True).stdout; r_=float(q.split('or ')[1].split(' m/day')[0])
        if abs(r_)>.5: W(f'boundaries add {r_:+.1f} m/day of sea level on average: run prep/conserve_volume.py')
    except Exception: pass
    if 'bulk' in on:
        for v,tn,lo,hi in(('uwnd','time',-75,75),('vwnd','time',-75,75),('Tair','time',-40,45),('qair','time',0,.04),('rain','rad_time',-.01,500),('lwrad','rad_time',50,600),('swrad','rad_time',-1,1300)):
            f=cover(c['frc'],v,tn,'bulk forcing'); 
            if f: d=Dataset(f); size(d,f,v,R); rng(d,f,v,lo,hi,m)
    else:
        for v in('sustr','svstr','shflux','swflux','swrad'): cover(c['frc'],v,'time','surface flux forcing')
    for v in dyes: cover(c['frc'],v+'_flx','dye_time','dye surface flux')
    if dyes and i is not None:
        for v in dyes: rng(i,c['ini'],v,-.01,1.01,m)
    if on&{'tides','tidepot'}:
        d=op(c['tide'])
        if d is not None:
            if 'omega' not in d.variables: E(f"{c['tide']}: no omega")
            else:
                w=np.asarray(d['omega'][:]); 
                if len(w)<c['ntides']: E(f"{c['tide']}: {len(w)} constituents, case expects {c['ntides']}")
                if w.max()>1e-3 or w.min()<=0: E(f"{c['tide']}: omega must be in rad/s")
            for v in(['ssh_Re','ssh_Im','u_Re','u_Im','v_Re','v_Im'] if 'tides' in on else [])+(['pot_Re','pot_Im'] if 'tidepot' in on else []): rng(d,c['tide'],v,-10,10)
    if 'rivers' in on:
        d=op(c['river'])
        if d is not None:
            nt=2+len(dyes); s=d['river_tracer'].shape
            if s[1]!=nt: E(f"{c['river']}: river_tracer has {s[1]} tracers, case has {nt} (run prep/add_dyes.py --river)")
            if s[2]!=c['nriv']: E(f"{c['river']}: {s[2]} rivers, case was built for {c['nriv']} (rebuild with --nriv)")
            cover([c['river']],'river_volume','river_time','rivers')
            if 'river_index' in d.variables:
                x=np.asarray(d['river_index'][:])>0; f=np.asarray(d['river_fraction'][:]); 
                if not x.any(): W('no river mouths inside this domain')
                if (x&m).any(): E('river cells must sit on land next to water')
                n=np.zeros(m.shape,bool); n[1:]|=m[:-1]; n[:-1]|=m[1:]; n[:,1:]|=m[:,:-1]; n[:,:-1]|=m[:,1:]
                if (x&~n).any(): E('a river cell has no water beside it')
                for q in np.unique(np.asarray(d['river_index'][:])[x]):
                    if abs(f[np.asarray(d['river_index'][:])==q].sum()-1)>1e-3: E(f'river {int(q)}: fractions do not add to 1')
    if 'extract' in on:
        d=op(c['edata'])
        if d is not None and any('up' in getattr(d[v],'output_vars','') for v in d.variables) and 'pflux' not in on: E('edata asks for up/vp: switch pflux on or the run stops')
    if not os.path.exists('roms'): (E if '--partition' in sys.argv else W)('no executable: run make and read make.log')
    if os.path.getsize('case.in')>0 and '--partition' in sys.argv and not bad:
        nx,ny=c['tiles']; fs={c['grid'],c['ini'],*c['bry'],*c['frc']}|({c['tide']} if on&{'tides','tidepot'} else set())|({c['river']} if 'rivers' in on else set())
        for f in fs: 
            r=subprocess.run(['partit',str(nx),str(ny),os.path.basename(f)],cwd=os.path.dirname(f) or '.',capture_output=True,text=True)
            n=len([x for x in os.listdir(os.path.dirname(f) or '.') if x.startswith(os.path.basename(f)[:-3]+'.') and x[len(os.path.basename(f))-2:-3].isdigit()])
            print(f'split {f}: {n} pieces'); 
            if n==0 or 'ambiguity' in r.stdout: E(f'{f}: partit could not split it: '+' '.join(r.stdout.split('ERROR:')[-1].split())[:200]); continue
            if n<nx*ny: E(f'{f}: split into {n} of {nx*ny} pieces. Too few open files allowed? Try: ulimit -n $(ulimit -Hn)')
    done(bad,warn)
def done(b,w):
    for x in b: print('PROBLEM ',x)
    for x in w: print('note    ',x)
    print('READY' if not b else f'NOT READY: {len(b)} problem(s)'); sys.exit(1 if b else 0)
main()
