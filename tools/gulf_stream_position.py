#!/usr/bin/env python3
"""Where is the Gulf Stream? The same measure for model output, GLORYS and satellite altimetry, set against PEACH.
  python gulf_stream_position.py GRID_2KM.nc NAME=FILES [NAME=FILES ...] [--days 2018-05-01 2018-06-24] [--png FIG.png]
FILES is a quoted pattern. Recognized: ROMS surface or history files (u, v on the 2 km grid, any time spacing), GLORYS (uo, vo), altimetry (ugos, vgos).
Printed: distance of the fastest surface water (within 500 km, currents smoothed over 20 km) east of the 200 m isobath at four latitudes,
and the time-mean surface speed along the slope (toward 45 degrees true) at the PEACH moorings A6 and A8. Mooring means there, over all depths, were 0.55 and 0.39 m/s."""
import sys,glob,argparse,os,datetime as dt,numpy as np
from netCDF4 import Dataset,num2date
from scipy.interpolate import LinearNDInterpolator,RegularGridInterpolator
from scipy.ndimage import uniform_filter1d,gaussian_filter1d
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument
a('grid'); a('sets',nargs='+'); a('--days',nargs=2,default=['2018-05-01','2018-06-24']); a('--png'); a('--every',type=float,default=0,help='hours between model records used'); o=p.parse_args()
LATS=(34.1,34.6,35.125,35.6); DX=2.; X=np.arange(0,500+DX,DX); SITES={'A6':(-75.311,34.952),'A8':(-75.682,34.571)}; REF=dt.datetime(2000,1,1)
day=lambda s:(dt.datetime.fromisoformat(s)-REF).days; D0,D1=map(day,o.days)
g=Dataset(o.grid); f=lambda n:np.asarray(g[n][:],float); lon=(f('lon_rho')+180)%360-180; lat,h,ang,m=f('lat_rho'),f('h'),f('angle'),f('mask_rho')
box=(lon>-79)&(lon<-67.5)&(lat>32.8)&(lat<37); k=np.cos(np.radians(35)); P=np.c_[lon[box]*k,lat[box]]; L=LinearNDInterpolator(P,(h*(m>0))[box])
T=[]                                                      # points: four lines and two moorings
for la in LATS:
    x=np.arange(-78.5,-72,.01); q=L(np.c_[x*k,np.full(x.size,la)]); q=np.nan_to_num(q); i=np.where((q[1:]>=200)&(q[:-1]<200))[0]; x0=x[i[-1]+1] if i.size else np.nan
    T.append(np.c_[x0+X/(111.19*np.cos(np.radians(la))),np.full(X.size,la)])
Q=np.vstack(T+[np.array(list(SITES.values()))]); n=X.size
import re
class Pieces:                                             # one output time split over the processors: put the box together, no joined file needed
    def __init__(s,F): s.F=F; s.D=None
    def get(s,v,r):
        if s.D is None:
            s.D=[]
            for f in s.F:
                d=Dataset(f); q=[int(x) for x in np.atleast_1d(d.partition)] if hasattr(d,'partition') else [0,1,1,1]; j,i=q[3]-1,q[2]-1; a_,b_=len(d.dimensions['eta_rho']),len(d.dimensions['xi_rho'])
                if box[j:j+a_,i:i+b_].any(): s.D.append((d,j,i))
                else: d.close()
        o=np.zeros(lon.shape)
        for d,j,i in s.D:
            x=d[v]; J,I=max(j-('eta_v' in x.dimensions),0),max(i-('xi_u' in x.dimensions),0); x=np.ma.filled(x[(r,-1) if x.ndim==4 else r].astype(float),0.); o[J:J+x.shape[0],I:I+x.shape[1]]=x      # u and v pieces after the first start one point earlier
        return o
    def close(s): [d.close() for d,_,_ in s.D or []]
def roms(F):
    H={}
    for f in F: m=re.match(r'(.*\.\d{14})\.\d+\.nc$',f); H.setdefault(m[1] if m else f,[]).append(f)
    F=[v for k,v in H.items() if len(v)>1 or k+'.nc' not in H]; last=-1e9
    tri=LinearNDInterpolator(P,np.zeros((len(P),2)))      # one triangulation, new values each time
    for q in F:
        d=Dataset(q[0]); tm=np.asarray(d['ocean_time'][:],float)/86400; us='u_surf' if 'u_surf' in d.variables else 'u'; d.close(); W=Pieces(q)
        for r,t in enumerate(tm):
            if not D0<=t<=D1 or t-last<o.every/24-1e-6: continue
            last=t; u,v=W.get(us,r),W.get('v'+us[1:],r); ur=np.zeros(lon.shape); vr=np.zeros(lon.shape)      # u sits half a cell west of the same index, v half a cell south
            ur[:,1:-1]=.5*(u[:,1:-1]+u[:,:-2]); vr[1:-1]=.5*(v[1:-1]+v[:-2]); w=(ur+1j*vr)*np.exp(1j*ang); tri.values=np.c_[w.real[box],w.imag[box]]; yield t,tri(Q*[k,1])
        W.close()
def regular(F,un,vn):
    for fn in F:
        d=Dataset(fn); c=lambda *N:next(np.asarray(d[q][:],float) for q in N if q in d.variables); x,y=c('longitude','lon'),c('latitude','lat'); x=(x+180)%360-180; t=d['time']; tt=[(dt.datetime(*q.timetuple()[:6])-REF).total_seconds()/86400 for q in num2date(t[:],t.units,getattr(t,'calendar','standard'))]
        for r,q in enumerate(tt):
            if D0<=q<=D1: S=(r,0) if d[un].ndim==4 else r; yield q,np.c_[tuple(RegularGridInterpolator((y,x),np.ma.filled(d[v][S].astype(float),0.))(Q[:,::-1]) for v in(un,vn))]
R={}
print(f'days {o.days[0]} to {o.days[1]}'); print('%-12s %5s  '%('','days')+'  '.join('%-20s'%('%.2f N: km (range)'%q) for q in LATS)+'  along slope, A6 and A8 (m/s)')
for s in o.sets:
    name,pat=s.split('=',1); F=sorted(glob.glob(os.path.expanduser(pat)))
    if not F: print(name,'no files match',pat); continue
    V=Dataset(F[0]).variables; it=regular(F,'uo','vo') if 'uo' in V else regular(F,'ugos','vgos') if 'ugos' in V else roms(F); tt,U=[],[]
    for t,w in it: tt.append(t); U.append(w)
    if not U: print(name,'no records in these days'); continue
    U=np.array(U); sp=np.hypot(U[...,0],U[...,1]); C=[]
    for q in range(len(LATS)):
        W=np.nan_to_num(U[:,q*n:(q+1)*n]); W=uniform_filter1d(W,max(1,int(20/DX)),axis=1); C.append(X[np.hypot(W[...,0],W[...,1]).argmax(1)])
    al=(U[:,-2:,0]+U[:,-2:,1])/np.sqrt(2); R[name]=(np.array(tt),np.array(C),U)
    print('%-12s %5d  '%(name,len(set(np.floor(np.array(tt)+1e-6))))+'  '.join('%-20s'%('%.0f (%.0f to %.0f)'%(c.mean(),c.min(),c.max())) for c in C)+'  %.2f  %.2f'%tuple(np.nanmean(al,0)))
print('The core should hug the slope at 34.1 to 35.1 N, and the last two numbers should be clearly positive.')
if o.png and R:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; F,A=plt.subplots(len(LATS),1,figsize=(7,8),sharex=True)
    for q,b in enumerate(A):
        for (nm,(t,C,_)),mk in zip(R.items(),'os^Dv'): j=np.argsort(t); b.plot(t[j]-D0,C[q][j],marker=mk,ms=3,lw=1,label=nm)
        b.set_title('%.2f N'%LATS[q],loc='left',fontsize=9); b.set_ylabel('km east of\n200 m isobath',fontsize=8); b.set_ylim(0,500)
    A[0].legend(fontsize=8,frameon=False,ncol=3); A[-1].set_xlabel(f'days since {o.days[0]}'); F.tight_layout(); F.savefig(o.png,dpi=150); print('wrote',o.png)
