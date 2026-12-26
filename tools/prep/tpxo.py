"""TPXO tides on the 2 km grid, and a check of their size and clock against tide gauges. Used by glorys_to_2km.py.
In ROMS a tide is  Re cos(w t) - Im sin(w t), w in rad/s and t in seconds since 2000-01-01, so Re + i Im must be  H f exp(i (V0 + u - G)):
H, G: gauge height and Greenwich phase; V0: the astronomical argument at 2000-01-01; f, u: 18.6-year corrections."""
import glob,numpy as np
from netCDF4 import Dataset
RATE=dict(M2=1.9322736,S2=2.,N2=1.8959820,K1=1.0027379,O1=.9295357)            # cycles a day
GAUGE={'Bermuda':(-64.703,32.373,dict(M2=(.367,358.6),S2=(.080,25.4),N2=(.085,336.9),K1=(.067,187.0),O1=(.054,192.7))),        # NOAA CO-OPS 2695540
       'Duck NC':(-75.747,36.183,dict(M2=(.474,358.0),S2=(.086,22.1),N2=(.115,338.5),K1=(.085,172.9),O1=(.056,190.9)))}        # NOAA CO-OPS 8651370
def astro(day):                                           # V0 at 2000-01-01 and f, u at that many days later
    s,h,p=218.3165-.5*13.17639648,280.4661-.5*.98564736,83.3532-.5*.11140353; N=np.radians(125.0445-.05295377*day)
    m=(1.0004-.0373*np.cos(N),-2.14*np.sin(N)); return dict(M2=(2*h-2*s,*m),S2=(0.,1.,0.),N2=(2*h-3*s+p,*m),K1=(h+90,1.006+.115*np.cos(N),-8.86*np.sin(N)),O1=(h-2*s+270,1.0089+.1871*np.cos(N),10.8*np.sin(N)))
def expected(c,H,G,day): V,f,u=astro(day)[c]; return H*f*np.exp(1j*np.radians(V+u-G))
def load(pat,names=('ssh','u','v','pot')):                # one file or its pieces -> omega, {name: complex (line, eta, xi)}
    F=sorted(glob.glob(pat)); w=None; R={}
    if not F: raise SystemExit(f'STOP: no tide files match {pat}')
    P=[]
    for f in F:
        d=Dataset(f); q=[int(x) for x in np.atleast_1d(d.partition)] if 'partition' in d.ncattrs() else [0,1,1,1]; w=np.asarray(d['omega'][:],float)
        for n in names:
            a=np.nan_to_num(np.ma.filled(d[n+'_Re'][:].astype(float),0.)+1j*np.ma.filled(d[n+'_Im'][:].astype(float),0.)); P.append((n,max(q[3]-1-(n=='v'),0),max(q[2]-1-(n=='u'),0),a))
        d.close()
    for n in names:
        S=[x for x in P if x[0]==n]; A=np.zeros((w.size,max(j+a.shape[1] for _,j,i,a in S),max(i+a.shape[2] for _,j,i,a in S)),complex)
        for _,j,i,a in S: A[:,j:j+a.shape[1],i:i+a.shape[2]]=a
        R[n]=A
    return w,R
def line(w,c): k=int(np.argmin(abs(w-RATE[c]*2*np.pi/86400))); return k if abs(w[k]*86400/2/np.pi-RATE[c])<2e-4 else None
def compare(w,ssh,lon,lat,mask,day,c0='M2'):               # {gauge: (km away, {line: file/expected})}
    o={}
    for g,(x,y,C) in GAUGE.items():
        r=np.hypot((lon-x)*np.cos(np.radians(y)),lat-y)*111.2+1e9*(mask<=0); j,i=np.unravel_index(r.argmin(),r.shape)
        if r[j,i]<=25: o[g]=(r[j,i],{c:(ssh[line(w,c),j,i],expected(c,H,G,day)) for c,(H,G) in C.items() if line(w,c) is not None})
    return o
good=lambda q:.85<abs(q[0])/abs(q[1])<1.15 and abs(np.degrees(np.angle(q[0]/q[1])))<15
def check(w,R,lon,lat,mask,dx,day,reach=(0,10,20,30,40)):
    """The tide file may have been interpolated with zeros on land, which shrinks every line near the coast and leaves its phase alone (seen at Duck: 0.44).
    If so, heights within so many km of land are replaced by the nearest height farther offshore. The shortest distance that brings all gauges
    within 15% is used. Currents are left as they are. dx: grid spacing in km. Changes R['ssh']."""
    from scipy.ndimage import distance_transform_edt
    away=distance_transform_edt(mask>0)*dx; raw=R['ssh']; done=False
    for D in reach:
        S=raw
        if D:
            i=distance_transform_edt((mask<=0)|(away<=D),return_distances=False,return_indices=True); S=raw[:,i[0],i[1]]*(mask>0)
        o=compare(w,S,lon,lat,mask,day)
        if not o: raise SystemExit('STOP: no gauge lies on this grid, so the tide could not be checked')
        print(f'  heights within {D} km of land replaced:' if D else '  tide file as it is:')
        for g,(r,q) in o.items(): print(f'    {g} ({r:.0f} km away), file/gauge:'+''.join(f'  {c} {abs(a):.3f}/{abs(e):.3f} m {np.degrees(np.angle(a/e)):+.0f} deg' for c,(a,e) in q.items()))
        if any(abs(np.degrees(np.angle(q['M2'][0]/q['M2'][1])))>=15 for _,q in o.values()): break         # a clock error is not a coast problem
        if all(good(q['M2']) for _,q in o.values()): done=True; break
    if 'pot' in R:
        k=line(w,'M2'); j,i=[n//2 for n in lat.shape]; V,f,u=astro(day)['M2']; e=.1679*f*np.cos(np.radians(lat[j,i]))**2*np.exp(1j*np.radians(V+u+2*lon[j,i])); a=R['pot'][k,j,i]; print(f'  tidal potential, M2 at the middle of the grid: {abs(a):.3f} m, equilibrium tide {abs(e):.3f} m, {np.degrees(np.angle(a/e)):+.0f} deg apart (self-attraction, if included, changes this somewhat)')
    if not done: raise SystemExit('STOP: the tide file does not match the gauges, so its size or clock is not what ROMS expects')
    if D: print(f'  used: heights within {D} km of land taken from farther offshore')
    R['ssh']=S; return D
def at(t,w,a): return np.real(np.exp(1j*np.outer(np.asarray(t)*86400,w))@a)      # t in days since 2000. a: (line, points)
