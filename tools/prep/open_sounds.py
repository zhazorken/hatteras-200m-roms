#!/usr/bin/env python3
"""Opens Pamlico, Albemarle (its eastern end) and the inlets in the 200 m grid, from NOAA's coastal relief model.
  python open_sounds.py nc200_grd.nc crm_nc.nc OUT_grd.nc [--hmin 3] [--png map.png]
crm_nc.nc: lat, lon, z (m, up) from scripts/20_sounds_depths.sh. In water shallower than 12 m the depth and the coast come from it; deeper than 20 m the grid
is unchanged, with a blend between. The outer 12 cells keep their land and the outer 30 cells their depths, so the edge data of the 600 m run still fit: the
sounds end at a wall along the northwest edge. A cell is water when half of it lies more than 0.3 m below the datum. No wetting and drying.
For demonstration: depths in the source are good to about 1 m at best, inlets move, and 200 m gives an inlet only a few cells."""
import sys,argparse,shutil,numpy as np
from netCDF4 import Dataset
from scipy.ndimage import map_coordinates,label
INLETS=dict(Oregon=(-75.53,35.775),Hatteras=(-75.765,35.19),Ocracoke=(-76.015,35.065),Beaufort=(-76.67,34.69))
BARRIER=[(-76.53,34.62),(-76.42,34.74),(-76.29,34.865),(-76.06,35.07),(-75.98,35.11),(-75.765,35.19),(-75.53,35.235),(-75.515,35.28),(-75.475,35.58),(-75.53,35.775),(-75.61,35.95),(-75.70,36.07),(-75.75,36.18),(-75.83,36.40)]
SOUNDS=BARRIER+[(-77.5,36.40),(-77.5,34.90),(-76.62,34.80)]      # the sounds lie landward of the barrier islands
def inside(lo,la,P):
    c=np.zeros(lo.shape,bool); x,y=np.array(P).T
    for a in range(len(P)):
        b=a-1; s=(y[a]>la)!=(y[b]>la); k=np.where(s); c[k]^=lo[k]<(x[b]-x[a])*(la[k]-y[a])/(y[b]-y[a])+x[a]
    return c
def smooth(h,q=.8/1.2):
    for _ in range(4000):
        o=h.copy(); h[:,1:]=np.maximum(h[:,1:],q*h[:,:-1]); h[:,:-1]=np.maximum(h[:,:-1],q*h[:,1:]); h[1:]=np.maximum(h[1:],q*h[:-1]); h[:-1]=np.maximum(h[:-1],q*h[1:])
        if np.abs(h-o).max()<1e-6: break
    return h
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument; a('grid'); a('crm'); a('out'); a('--hmin',type=float,default=3.); a('--png'); o=p.parse_args()
    g=Dataset(o.grid); G=lambda n:np.asarray(g[n][:],float); lo,la,h0,m0=(G('lon_rho')+180)%360-180,G('lat_rho'),G('h'),G('mask_rho')>0; M,L=h0.shape
    c=Dataset(o.crm); x,y,z=np.asarray(c['lon'][:],float),np.asarray(c['lat'][:],float),np.ma.filled(c['z'][:].astype('f4'),np.nan)
    if y[0]>y[-1]: y,z=y[::-1],z[::-1]
    ix,iy=(lo-x[0])/(x[1]-x[0]),(la-y[0])/(y[1]-y[0]); ok=(ix>1)&(iy>1)&(ix<len(x)-2)&(iy<len(y)-2); k=np.where(ok&((h0<25)|~m0)); wet=np.zeros(len(k[0])); dep=wet.copy(); gx=[np.gradient(q) for q in(ix,iy)]; nan=np.isnan(z); z[nan]=0; X,Y=np.meshgrid(x,y); gap=(z<-.05)&(z>-.15)&(X>-76.05)&(X<-75.58)&(Y>35.72)&(Y<36.15); z[gap]=-o.hmin; del X,Y;      # the source holds -0.1 m in all of Croatan Sound: no data. Given the least depth, so that Albemarle joins Pamlico
    n=4
    for s in (np.arange(n)+.5)/n-.5:                          # 16 points in every cell
        for t in (np.arange(n)+.5)/n-.5: v=-map_coordinates(z,[(iy+s*gx[1][0]+t*gx[1][1])[k],(ix+s*gx[0][0]+t*gx[0][1])[k]],order=1); w=v>.3; wet+=w/n**2; dep+=np.where(w,v,0)/n**2
    F=np.zeros((M,L)); D=np.zeros((M,L)); F[k]=wet; D[k]=dep/np.maximum(wet,1e-6); J,I=np.mgrid[:M,:L]; e=np.minimum.reduce([J,I,M-1-J,L-1-I]); use=np.zeros((M,L),bool); use[k]=True; deep=m0&(h0>15)
    m=np.where(use&~deep&(e>=12),F>=.5,m0)
    for _ in range(50):                                        # dead ends and one-cell channels
        q=np.pad(m,1,mode='edge'); u=q[1:-1,:-2].astype(int)+q[1:-1,2:]; v=q[:-2,1:-1].astype(int)+q[2:,1:-1]; b=m&((u==0)|(v==0))&(e>=12)
        if not b.any(): break
        m=m&~b
    lb,_=label(m); m=lb==np.argmax(np.bincount(lb[m])); r=np.clip((h0-12)/8,0,1); r=np.where(use&m&~(m0&(h0>20)),np.where(m0,r,0),1.); d=np.where(F>.05,np.clip(D,o.hmin,12.),o.hmin)      # 12 m at most: the source has single deep points, to 37 m, in Ocracoke Inlet
    h=r*h0+(1-r)*d; a=np.clip(e/30,0,1); a=.5-.5*np.cos(np.pi*a); h=np.where(m,a*h+(1-a)*np.maximum(h0,h),np.where(e<12,h0,o.hmin)); w=m.copy(); hh=np.where(w,h,o.hmin); rim=e<3; hh=np.maximum(smooth(hh),o.hmin); h=np.where(rim,h0,hh)
    S=inside(lo,la,SOUNDS)&m; shutil.copyfile(o.grid,o.out)
    with Dataset(o.out,'a') as q:
        q['h'][:]=h; q['mask_rho'][:]=m.astype(float); q.sounds='opened from the NOAA coastal relief model, '+o.crm
        v=q.createVariable('mask_sounds','f8',('eta_rho','xi_rho')); v[:]=S.astype(float); v.long_name='1 in the sounds, landward of the barrier islands'
    rx=max((abs(np.diff(h,axis=x_))/(h.take(range(1,h.shape[x_]),x_)+h.take(range(h.shape[x_]-1),x_))*m.take(range(1,h.shape[x_]),x_)*m.take(range(h.shape[x_]-1),x_)).max() for x_ in(0,1)); km=.2
    print(f'{o.out}: water {m0.sum()} -> {m.sum()} cells; sounds {S.sum()*km*km:.0f} km2, median depth {np.median(h[S]) if S.any() else 0:.1f} m, least depth {h[m].min():.1f} m, rx0 {rx:.2f}; rim unchanged: {bool((m[e<12]==m0[e<12]).all())}')
    print(f'note: {gap.sum()} points of Croatan Sound have no depth in the source and were given {o.hmin:g} m; {nan.sum()} empty points offshore are not used')
    bad=0
    for nm,(a0,b0) in INLETS.items():                          # open? count the cells where ocean and sound water touch nearby
        kmd=np.hypot((lo-a0)*np.cos(np.radians(b0)),la-b0)*111.2; nr=kmd<4; A=S&nr; B=(m&~S)&nr; t=(A[:,1:]&B[:,:-1]).sum()+(A[:,:-1]&B[:,1:]).sum()+(A[1:]&B[:-1]).sum()+(A[:-1]&B[1:]).sum(); print(f'  {nm:9s} {"open" if t else "CLOSED"}: about {t*km/1.27:.1f} km wide, deepest {h[nr&m].max() if (nr&m).any() else 0:.0f} m within 4 km') if nm!='Beaufort' else print(f'  {nm:9s} {int((nr&m).sum())} water cells within 4 km'); bad+=(t==0 and nm!='Beaufort')
    if bad: print('NOTE: an inlet is closed. Look at the map.')
    near=np.zeros_like(m)
    for a0,b0 in INLETS.values(): near|=np.hypot((lo-a0)*.82,la-b0)*111.2<4
    T=np.zeros_like(m); A,B=S,m&~S; T[:,1:]|=A[:,1:]&B[:,:-1]; T[:,:-1]|=A[:,:-1]&B[:,1:]; T[1:]|=A[1:]&B[:-1]; T[:-1]|=A[:-1]&B[1:]; T&=~near&(la>34.85); lb,n=label(T,np.ones((3,3)))
    if n: print(f'  other openings through the barrier islands: {n}, at '+', '.join(f'{lo[lb==q].mean():.2f} {la[lb==q].mean():.2f} ({(lb==q).sum()} cells)' for q in range(1,min(n,12)+1)))
    if o.png:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig,ax=plt.subplots(2,2,figsize=(13,12)); H=np.where(m,h,np.nan)
        for q,(t,b) in zip(ax.flat,{'Sounds':(-76.95,-75.35,34.55,36.3),'Oregon Inlet':(-75.75,-75.42,35.63,35.92),'Hatteras Inlet':(-75.95,-75.60,35.06,35.34),'Ocracoke Inlet':(-76.22,-75.86,34.94,35.22)}.items()):
            s=(lo>b[0]-.1)&(lo<b[1]+.1)&(la>b[2]-.1)&(la<b[3]+.1); jj,ii=np.where(s); f=np.s_[jj.min():jj.max()+1,ii.min():ii.max()+1]; im=q.pcolormesh(lo[f],la[f],H[f],cmap='viridis_r',vmin=0,vmax=15,shading='nearest',rasterized=True); q.set_facecolor('#c9bfae'); q.set_xlim(b[:2]); q.set_ylim(b[2:]); q.set_aspect(1/.815); q.set_title(t,loc='left'); fig.colorbar(im,ax=q,label='Depth (m)',extend='max',shrink=.85)
        fig.tight_layout(); fig.savefig(o.png,dpi=80); print('map: '+o.png)
if __name__=='__main__': main()
