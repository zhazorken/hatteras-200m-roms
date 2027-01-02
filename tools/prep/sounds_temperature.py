#!/usr/bin/env python3
"""Temperature in the sounds, from observations, in the start files of a run that has NOT started.   python sounds_temperature.py CASE_DIR GRID.nc [--no-download]
The sounds began with the temperature of the nearest sea water: 18 C in Albemarle beside 24 to 25 C in Pamlico. New values, the same at all depths:
  north of 35.95 N   Albemarle from 12 measurements of May and June 2018 (tools/sounds_north_2018.csv), brought to the day of the start along a straight line in time
  south of 35.6 N    the middle value of Pamlico in the model, moved to the mean of the ModMon stations (around the start, 10 days) and, within about 25 km, to each of them, if they can be downloaded
  between            a smooth passage. Within a few km of the inlets the water of the model stays.
Only temperature changes, only in the sounds, in both records of each piece. The restart files of the run before are NOT touched: links in CASE_DIR/input are replaced by changed copies.
Running it twice gives the same result, since it always begins from those restart files."""
import sys,os,re,csv,glob,shutil,datetime as dt,numpy as np
from netCDF4 import Dataset
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); from open_sounds import INLETS
D0=dt.date(2000,1,1); num=lambda s:(dt.date.fromisoformat(s[:10])-D0).days+.5
def north(t0):
    R=[r for r in csv.DictReader(l for l in open(H+'/../sounds_north_2018.csv') if l[0]!='#')]; S={r['station'].split()[0]:{} for r in R}
    for r in R: S[r['station'].split()[0]][num(r['date'])]=float(r['temperature'])
    rate=np.mean([(q[max(q)]-q[min(q)])/(max(q)-min(q)) for q in S.values() if len(q)>1]); v=[q[min(q)]+rate*(t0-min(q)) for q in S.values()]; print(f'Albemarle: {len(v)} stations, warming {rate:.3f} C a day, {np.mean(v):.1f} C at the start (stations {min(v):.1f} to {max(v):.1f})'); return float(np.mean(v))
def main():
    C,G=sys.argv[1:3]; t=open(C+'/case.in').read(); ini=C+'/'+re.search(r'initial:[^\n]*\n\s*\d+\s*\n\s*(\S+)\.nc',t)[1]; F=sorted(f for f in glob.glob(ini+'.*.nc') if re.search(r'\.\d+\.nc$',f)); 
    if os.listdir(C+'/out'): raise SystemExit(f'STOP: {C}/out holds output. The run has started: nothing changed.')
    if not F: raise SystemExit('STOP: no start files '+ini+'.*.nc')
    src=[]      # the restart files of the run before, also when this was run already
    for f in F: k=f+'.from'; src.append(os.path.realpath(f) if os.path.islink(f) else open(k).read() if os.path.exists(k) else None)
    if None in src: raise SystemExit('STOP: the start files are not links to restart files')
    g=Dataset(G); S=np.asarray(g['mask_sounds'][:])>0; lo=(np.asarray(g['lon_rho'][:],float)+180)%360-180; la=np.asarray(g['lat_rho'][:],float); M,L=S.shape
    T=np.full((M,L),np.nan); place=[]
    for f in src:
        with Dataset(f) as d:
            q=[int(x) for x in np.atleast_1d(d.partition)] if hasattr(d,'partition') else [0,1,1,1]; v=d['temp']; J,I=q[3]-1,q[2]-1; sl=(slice(J,J+v.shape[2]),slice(I,I+v.shape[3])); place.append(sl); nt=v.shape[0]
            if S[sl].any(): x=np.ma.filled(v[nt-1,-1],np.nan); x[(x<0.1)|(x>50)]=np.nan; T[sl]=x
            t0=float(d['ocean_time'][nt-1])/86400
    if sum((a.stop-a.start)*(b.stop-b.start) for a,b in place)!=M*L: raise SystemExit('STOP: the pieces do not cover the grid. Nothing changed.')
    dist=lambda a,b:np.hypot((lo-a)*.815,la-b)*111.2
    km=np.min([dist(a,b) for n,(a,b) in INLETS.items() if n!='Beaufort'],0); pam=S&(la>35.1)&(la<35.5); P=float(np.nanmedian(T[pam])); A=north(t0); w=np.clip((la-35.6)/.35,0,1); w=w*w*(3-2*w); N=P*(1-w)+A*w; W=1-np.exp(-np.maximum(km-3,0)/6); adj=np.zeros((M,L))
    try:
        if '--no-download' in sys.argv: raise RuntimeError('not asked for')
        from get_salinity import secoora; d=lambda n:D0+dt.timedelta(int(t0)+n); R,n,k,_=secoora('sea_water_temperature',d(-25),d(25)); Q={}
        for r in R:
            if 5<r[6]<36: x=np.exp(-.5*((num(r[5])-t0)/10)**2); q=Q.setdefault((round(r[2],3),round(r[3],3)),[0,0,r[1]]); q[0]+=x*r[6]; q[1]+=x
        J,I=np.where(S); use=[]
        for (a,b),q in Q.items():
            e=np.hypot((lo[J,I]-a)*.815,la[J,I]-b)*111.2; i=e.argmin()
            if e[i]<5 and q[1]>.05: use.append((a,b,q[0]/q[1],N[J[i],I[i]],q[2]))
        if not use: raise RuntimeError('no station with temperature in the sounds')
        X=np.array([u[:4] for u in use]); off=float((X[:,2]-X[:,3]).mean()); N=N+off*(1-w); X[:,3]+=off; D=lambda a,b,c,d_:np.hypot((a-c)*.815,b-d_)*111.2; c=lambda q:np.exp(-.5*(q/25)**2); z=np.linalg.solve(c(D(X[:,0][:,None],X[:,1][:,None],X[:,0],X[:,1]))+np.eye(len(X))*.3,X[:,2]-X[:,3])
        for a,b in zip(X,z): adj[J,I]+=b*c(D(lo[J,I],la[J,I],a[0],a[1]))
        print(f'ModMon: {len(use)} stations, observed {X[:,2].min():.1f} to {X[:,2].max():.1f}, mean {X[:,2].mean():.1f}; the model had {P:.1f}; Pamlico moved by {off:+.1f}, near the stations by another {adj[S].min():+.1f} to {adj[S].max():+.1f}')
    except Exception as e: print('ModMon temperature not used:',type(e).__name__,str(e)[:120],'- Pamlico keeps its middle value')
    B=np.clip(N+adj,10,32); new=T+W*(B-T); areas=(('Albemarle',S&(la>35.97)),('Croatan',S&(la>35.75)&(la<35.92)&(lo>-75.85)),('Pamlico',pam),('Neuse',S&(la<35.1)&(lo<-76.6)))
    for n,a in areas: print(f'  {n:10s} before {np.nanmean(T[a]):5.1f} ({np.nanmin(T[a]):.1f} to {np.nanmax(T[a]):.1f})   after {np.nanmean(new[a]):5.1f} ({np.nanmin(new[a]):.1f} to {np.nanmax(new[a]):.1f})')
    if not np.isfinite(new[S]).all(): raise SystemExit('STOP: gaps in the new temperature. Nothing changed.')
    n=0
    for f,s,sl in zip(F,src,place):
        k=S[sl]
        if not k.any():
            continue
        tmp=f+'.part'; shutil.copyfile(s,tmp); os.chmod(tmp,0o644)
        with Dataset(tmp,'a') as d:
            d.set_auto_mask(False); v=d['temp']
            for r in range(v.shape[0]):
                x=np.asarray(v[r]); x[:,k]+=(W[sl]*(B[sl]-x))[:,k]; v[r]=x
        open(f+'.from','w').write(s); os.replace(tmp,f); n+=1
    with Dataset(F[int(np.argmax([S[q].sum() for q in place]))]) as d: ok=np.isfinite(np.ma.filled(d['temp'][:],np.nan)).all()
    if not ok: raise SystemExit('STOP: bad values in a changed piece')
    print(f'TEMPERATURE DONE: {n} of {len(F)} pieces changed, start day {t0:.4f}. The restart files of the run before are as they were.')
if __name__=='__main__': main()
