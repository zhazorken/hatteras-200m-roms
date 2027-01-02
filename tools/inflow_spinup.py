#!/usr/bin/env python3
"""How far from the inflow edge of a nest does it take until the nest has its own fine structure?
  python inflow_spinup.py OUT --child GRID.nc 'RUN/out/*_rnd.*.nc[,MORE]' --parent GRID.nc 'RUN/out/*_rnd.*.nc' --days 2018-05-12 2018-05-30 [--every 12] [--jobs 8]
Reads hourly SURFACE currents, one snapshot every 12 hours. Writes OUT.npz and OUT.png and prints a table. Runs no model.
At each place: kinetic energy of scales below 10 km and below 30 km (flow minus its Gaussian average, half power at that wavelength, water only) and the
mean square of vorticity / f. Each is averaged in time, in the nest and in its parent at the SAME places, and then over rows of 20 km by distance from the
south edge, where the Gulf Stream comes in. The ratio nest / parent takes out what the coast and the slope do to both runs. Where the ratio stops rising,
the nest has made its own fine structure.
"levels off": first distance where the ratio is, for 60 km on end, at 85% or more of its median between 200 km and 60 km from the far edge. Given for all days and for
each half of the days: if the two halves differ much, do not trust it. The last 60 km can be disturbed by the outflow edge."""
import os,sys,argparse,numpy as np
from multiprocessing import Pool
from scipy.ndimage import gaussian_filter,distance_transform_edt
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from make_movies import Run,day
NAMES=['energy below 10 km (cm2/s2)','energy below 30 km (cm2/s2)','(vorticity / f) squared']; BIN=20.; END=60.
def hp(a,m,dx,lam):
    s=.1325*lam/dx; w=gaussian_filter(m.astype('f4'),s,mode='nearest',truncate=3); return (a-gaussian_filter(a*m,s,mode='nearest',truncate=3)/np.maximum(w,1e-3))*m      # half power at wavelength lam
def one(q):
    k,h=q; R,box=S[k]; j0,j1,i0,i1=box; a,r=R.at[h]; r0,o=R.read(a,[r],('u_surf','v_surf'),box); u,v=o['u_surf'][0],o['v_surf'][0]; W=(slice(j0,j1),slice(i0,i1)); m=R.mask[W]; dx=1e-3/R.pm[W].mean()
    z=np.zeros_like(u); z[:-1,:-1]=(R.pm[W][:-1,:-1]*(v[:-1,1:]-v[:-1,:-1])-R.pn[W][:-1,:-1]*(u[1:,:-1]-u[:-1,:-1]))/R.f[W][:-1,:-1]; w=m[:-1,:-1]&m[1:,:-1]&m[:-1,1:]&m[1:,1:]; z[:-1,:-1]*=w
    U,V=u.copy(),v.copy(); U[:,1:]=.5*(u[:,1:]+u[:,:-1]); V[1:]=.5*(v[1:]+v[:-1]); U*=m; V*=m
    return k,h,np.stack([5e3*(hp(U,m,dx,l)**2+hp(V,m,dx,l)**2) for l in(10.,30.)]+[z*z]).astype('f4')
def level(d,r,far):
    p=(d>=200)&(d<=far-END)&np.isfinite(r)
    if p.sum()<2: return np.nan,np.nan
    q=np.median(r[p]); g=np.flatnonzero((d<=far-END)&np.isfinite(r)); ok=r[g]>=.85*q; k=[i for i in range(len(g)-2) if ok[i:i+3].all()]; return (d[g[k[0]]]-BIN/2 if k else np.nan),q
def main():
    global S
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument; a('out'); a('--child',nargs=2,required=True); a('--parent',nargs=2,required=True); a('--days',nargs=2,required=True); a('--every',type=int,default=12); a('--jobs',type=int,default=8); a('--names',default='nest,parent'); o=p.parse_args()
    t0,t1=map(day,o.days); C,P=Run(*o.child,t0,t1),Run(*o.parent,t0,t1); c=np.cos(np.radians(C.lat.mean()))
    H=[h for h in sorted(set(C.at)&set(P.at)) if h%o.every==0 and t0*24-.01<=h<=t1*24+.01]
    if len(H)<2: raise SystemExit(f'only {len(H)} snapshots that both runs have in these days')
    near=(P.lon>C.lon.min()-.5)&(P.lon<C.lon.max()+.5)&(P.lat>C.lat.min()-.5)&(P.lat<C.lat.max()+.5); J,I=np.where(near); b=(J.min(),J.max()+1,I.min(),I.max()+1); S=dict(c=(C,(0,C.Mm,0,C.L)),p=(P,b))
    print(f'{len(H)} snapshots, {o.days[0]} to {o.days[1]}',flush=True); half=H[len(H)//2]; A={(k,q):0. for k in 'cp' for q in(0,1)}; n=[0,0]
    with Pool(o.jobs) as pool:
        for k,h,x in pool.imap_unordered(one,[(k,h) for h in H for k in 'cp']): A[k,int(h>=half)]=A[k,int(h>=half)]+x
    n=[sum(h<half for h in H),sum(h>=half for h in H)]
    dx=1e-3/C.pn.mean(); far=C.Mm*dx; dist=(np.arange(C.Mm)+.5)*dx; W=(slice(b[0],b[1]),slice(b[2],b[3])); _,near_=cKDTree(np.c_[P.lon[W].ravel()*c,P.lat[W].ravel()]).query(np.c_[C.lon.ravel()*c,C.lat.ravel()]); pm=P.mask[W].ravel()[near_].reshape(C.lon.shape)
    sea=C.h>=200; sea&=C.mask; off=distance_transform_edt(~sea)*dx; on=distance_transform_edt(C.h>=200)*dx; rim=np.zeros(C.mask.shape,bool); e=int(15/dx); rim[:,:e]=rim[:,-e:]=True; good=C.mask&pm&~rim
    Z={'Gulf Stream (10 km shoreward to 80 km seaward of the 200 m isobath)':good&(off<=10)&(on<=80)&(C.h>50),'shelf (15 to 100 m deep)':good&(C.h>=15)&(C.h<100)}
    brk=np.array([C.lat[j,np.flatnonzero(sea[j])[0]] if sea[j].any() else np.nan for j in range(C.Mm)]); nb=int(far/BIN); d=(np.arange(nb)+.5)*BIN; row=np.minimum((dist/BIN).astype(int),nb-1); blat=np.array([np.nanmean(brk[row==q]) for q in range(nb)]); sv=dict(distance=d,latitude=blat,names=NAMES); cn,pn=o.names.split(',')
    fig,ax=plt.subplots(2,3,figsize=(11,6),sharex=True,constrained_layout=True)
    for iz,(zn,zm) in enumerate(Z.items()):
        rr=np.broadcast_to(row[:,None],zm.shape)[zm]; cnt=np.bincount(rr,minlength=nb).astype(float); cnt[cnt<(20/dx)*5/dx]=np.nan; f=lambda k,i,w:np.bincount(rr,(sum(A[k,q][i] for q in w)/sum(n[q] for q in w) if k=='c' else (sum(A[k,q][i] for q in w)/sum(n[q] for q in w)).ravel()[near_].reshape(zm.shape))[zm],nb)/cnt
        T=np.array([[[f(k,i,w) for w in((0,1),(0,),(1,))] for k in 'cp'] for i in range(3)]); r=T[:,0]/T[:,1]; sv['gulf_stream' if iz==0 else 'shelf']=T      # quantity, nest/parent, all/first half/second half, row
        print(f'\n{zn}\n  km from   lat. of      below 10 km            below 30 km          (vorticity/f)^2\n  inflow   the break  {cn:>6s} {pn:>6s} ratio   {cn:>6s} {pn:>6s} ratio   {cn:>6s} {pn:>6s} ratio')
        for q in range(nb):
            if np.isfinite(cnt[q]): print(f'  {d[q]-BIN/2:3.0f}-{d[q]+BIN/2:3.0f}   {blat[q]:6.2f}   '+'   '.join(f'{T[i,0,0,q]:6.{1 if i<2 else 3}f} {T[i,1,0,q]:6.{1 if i<2 else 3}f} {r[i,0,q]:5.2f}' for i in range(3)))
        for i in range(3):
            l=[level(d,r[i,w],far) for w in range(3)]; s=lambda x:'not found' if np.isnan(x) else f'{x:.0f} km'; print(f'  {NAMES[i].split(" (cm")[0]}: levels off at {s(l[0][0])} (first half {s(l[1][0])}, second half {s(l[2][0])}), ratio there {l[0][1]:.2f}'+('' if np.isnan(l[0][0]) else f'; shelf break at {np.interp(l[0][0],d,blat):.2f} N'))
            x=ax[iz,i]; x.plot(d,r[i,1],color='0.7',lw=1,label='first half of the days'); x.plot(d,r[i,2],color='0.5',lw=1,ls='--',label='second half'); x.plot(d,r[i,0],'k',lw=2,label='all days'); x.axhline(l[0][1],color='C1',lw=1,ls=':',label='level it reaches'); x.axvspan(far-END,far,color='0.92'); x.set_ylim(0); x.set_xlim(0,far); x.spines[['top','right']].set_visible(False)
            if not np.isnan(l[0][0]): x.axvline(l[0][0],color='C0',lw=1.2)
            if iz==0: x.set_title(NAMES[i].split(' (cm')[0],loc='left',fontsize=10)
            else: x.set_xlabel('Distance from the south edge (km)')
            if i==0: x.set_ylabel(('Gulf Stream' if iz==0 else 'Shelf')+f'\n{cn} / {pn}')
    ax[0,0].legend(frameon=False,fontsize=8); fig.savefig(o.out+'.png',dpi=200); np.savez_compressed(o.out+'.npz',**sv); print(f'\nwrote {o.out}.npz and {o.out}.png')
if __name__=='__main__': main()
