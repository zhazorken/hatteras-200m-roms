#!/usr/bin/env python3
"""Movies (MP4) of the hourly surface fields of the 600 m run, inside its 2 km parent.
  python make_movies.py OUTDIR --nest GRID.nc 'RUN/out/*_rnd.*.nc[,MORE]' --parent GRID.nc 'RUN/out/*_rnd.*.nc' [--only vorticity,late_May_event] [--jobs 16] [--still 2018-05-22T12]
Movies: vorticity, temperature, salinity, speed (43 days, hourly), four_fields (every 2 h), late_May_event (close-up, 12 to 30 May, hourly) and
vorticity_2km_600m (the two runs side by side, every 2 h). Outside the thin box the 2 km run fills the map. Vorticity is divided by the Coriolis parameter.
Nothing is smoothed and tides are left in. A movie that exists is skipped, so a stopped job can be submitted again. --still writes one picture of each instead.
Needs matplotlib, cmocean and imageio-ffmpeg (pip install, once)."""
import os,re,sys,glob,argparse,shutil,subprocess,tempfile,time,datetime as dt,numpy as np
from multiprocessing import Pool
from netCDF4 import Dataset
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from PIL import Image,ImageDraw,ImageFont
import cmocean,imageio_ffmpeg
REF=dt.datetime(2000,1,1); day=lambda s:(dt.datetime.fromisoformat(s)-REF).total_seconds()/86400
F=dict(vort=(('u_surf','v_surf'),cmocean.cm.balance,(-1,1),'Surface vorticity / f'),temp=(('t_surf',),cmocean.cm.thermal,(14,29),'Surface temperature (°C)'),
       salt=(('s_surf',),cmocean.cm.haline,(29,36.6),'Surface salinity'),speed=(('u_surf','v_surf'),cmocean.cm.speed_r,(0,2),'Surface speed (m/s)'))
ALL=(-79.5,-70.1,30.2,37.9); NEAR=(-78.7,-74.5,32.8,35.8); W0,W1='2018-05-01T01','2018-06-13T00'
CAPE=(-77.0,-74.7,34.45,36.35); BOX2=(-78.6,-72.1,31.5,36.95)
# name: panels (field, runs drawn from the back to the front, title, color limits), map, first and last time, hours per frame, frames a second, panels across, size of a map in pixels (height)
M=dict(vorticity=([('vort','pn','600 m run in its 2 km parent',None)],ALL,W0,W1,1,30,1,960),temperature=([('temp','pn','600 m run in its 2 km parent',None)],ALL,W0,W1,1,30,1,960),
       salinity=([('salt','pn','600 m run in its 2 km parent',None)],ALL,W0,W1,1,30,1,960),speed=([('speed','pn','600 m run in its 2 km parent',None)],ALL,W0,W1,1,30,1,960),
       four_fields=([(f,'pn',t,None) for f,t in(('temp','Temperature'),('salt','Salinity'),('vort','Vorticity'),('speed','Speed'))],ALL,W0,W1,2,20,2,620),
       late_May_event=([('temp','pn','Temperature',(19,28)),('vort','pn','Vorticity',None)],NEAR,'2018-05-12T00','2018-05-30T00',1,18,2,760),
       vorticity_2km_600m=([('vort','p','2 km run',None),('vort','pn','600 m run inside it',None)],ALL,W0,W1,2,20,2,760))
M2=dict(sounds=([('salt','pns','Salinity, 200 m run with the sounds open',(2,36)),('speed','pns','Surface speed',(0,1.6))],CAPE,W0,W1,1,10,2,860),nests_vorticity=([('vort','pns','2 km, 600 m and 200 m runs',(-1.5,1.5))],ALL,W0,W1,1,10,1,960),nests_temperature=([('temp','pns','2 km, 600 m and 200 m runs',(15,28))],ALL,W0,W1,1,10,1,960),sounds_vorticity=([('vort','pns','200 m run inside the 600 m run',(-2,2))],BOX2,W0,W1,1,10,1,960),sounds_temperature=([('temp','pns','200 m run inside the 600 m run',(17,28))],BOX2,W0,W1,1,10,1,960))      # with --inner
class Run:
    def __init__(s,grid,files,t0,t1):
        g=Dataset(grid); G=lambda n:np.asarray(g[n][:],float); s.lon,s.lat,s.mask,s.h,s.f,s.pm,s.pn=(G('lon_rho')+180)%360-180,G('lat_rho'),G('mask_rho')>0,G('h'),G('f'),G('pm'),G('pn'); s.L=s.lon.shape[1]; s.Mm=s.lon.shape[0]; H={}
        for f in [f for q in files.split(',') for f in sorted(glob.glob(os.path.expanduser(q)))]: r=re.match(r'(.*\.\d{14})\.\d+\.nc$',f); H.setdefault(r[1] if r else f,[]).append(f)
        if not H: raise SystemExit('STOP: no files match '+files)
        s.sets=[]; s.when=[]; s.at={}
        for k,v in H.items():
            z=(dt.datetime.strptime(re.search(r'\.(\d{14})',k)[1],'%Y%m%d%H%M%S')-REF).total_seconds()/86400
            if z>t1+.1 or z<t0-31 or (len(v)==1 and k+'.nc' in H and False): continue
            with Dataset(v[0]) as d: tt=np.asarray(d['ocean_time'][:],float)/86400
            if tt[-1]<t0-.1: continue
            s.sets.append(v); s.when+=[(round(x*24),len(s.sets)-1,i) for i,x in enumerate(tt) if abs(x*24-round(x*24))<.03]
        for h,a,i in s.when: s.at[h]=(a,i)
        s.place=[]                                            # first index and size of each piece
        for f in s.sets[0]:
            with Dataset(f) as d: q=[int(x) for x in np.atleast_1d(d.partition)] if hasattr(d,'partition') else [0,1,1,1]; s.place.append((re.search(r'\.(\d+)\.nc$',f)[1] if len(s.sets[0])>1 else '',q[3]-1,q[2]-1,len(d.dimensions['eta_rho']),len(d.dimensions['xi_rho'])))
    def read(s,a,recs,names,box):
        j0,j1,i0,i1=box; near={p[0] for p in s.place if p[1]-1<j1 and p[1]+p[3]>j0 and p[2]-1<i1 and p[2]+p[4]>i0}; r0,r1=min(recs),max(recs)+1; o={n:np.zeros((r1-r0,j1-j0,i1-i0),'f4') for n in names}
        for f in s.sets[a]:
            if len(s.sets[a])>1 and re.search(r'\.(\d+)\.nc$',f)[1] not in near: continue
            with Dataset(f) as d:
                q=[int(x) for x in np.atleast_1d(d.partition)] if hasattr(d,'partition') else [0,1,1,1]
                for n in names:
                    v=d[n]; J,I=max(q[3]-1-('eta_v' in v.dimensions),0),max(q[2]-1-('xi_u' in v.dimensions),0); y,z=max(J,j0),min(J+v.shape[1],j1); b,e=max(I,i0),min(I+v.shape[2],i1)
                    if y<z and b<e: x=np.ma.filled(v[r0:r1,y-J:z-J,b-I:e-I],0.); x[abs(x)>1e3]=0; o[n][:,y-j0:z-j0,b-i0:e-i0]=x
        return r0,o
def field(R,k,o,r,box):
    j0,j1,i0,i1=box; S=(slice(j0,j1),slice(i0,i1))
    if k in('temp','salt'): return o[F[k][0][0]][r]
    u,v=o['u_surf'][r],o['v_surf'][r]
    if k=='speed': a,b=u.copy(),v.copy(); a[:,1:]=.5*(u[:,1:]+u[:,:-1]); b[1:]=.5*(v[1:]+v[:-1]); return np.hypot(a,b)
    z=np.zeros_like(u); z[:-1,:-1]=(R.pm[S][:-1,:-1]*(v[:-1,1:]-v[:-1,:-1])-R.pn[S][:-1,:-1]*(u[1:,:-1]-u[:-1,:-1]))/R.f[S][:-1,:-1]; m=R.mask[S]; w=m[:-1,:-1]&m[1:,:-1]&m[:-1,1:]&m[1:,1:]; z[:-1,:-1]*=w; return z      # u(i), v(j) in these arrays lie after rho(i), rho(j)
def setup(name):
    P,mp,a,b,ev,fps,nc,hp=M[name]; P=[(k,''.join(q for q in r_ if q in RUN),t_,l_) for k,r_,t_,l_ in P]; nr=-(-len(P)//nc); c=np.cos(np.radians((mp[2]+mp[3])/2)); wp=int(round(hp*(mp[1]-mp[0])*c/(mp[3]-mp[2]))); l,r,t,bt,gx,gy=70,125,78,42,(190),64; W=l+nc*wp+(nc-1)*gx+r; H=t+nr*hp+(nr-1)*gy+bt; W+=W%2; H+=H%2
    fig=plt.figure(figsize=(W/100,H/100),dpi=100); base=np.full((H,W,3),255,'u1'); pan=[]; N=RUN.get('n')
    x=mp[0]+(np.arange(wp)+.5)/wp*(mp[1]-mp[0]); y=mp[3]-(np.arange(hp)+.5)/hp*(mp[3]-mp[2]); X,Y=np.meshgrid(x,y)
    near={}
    for k in {q for p in P for q in p[1]}:                    # for each pixel: the nearest grid point of each run
        R=RUN[k]; s=(R.lon>mp[0]-.3)&(R.lon<mp[1]+.3)&(R.lat>mp[2]-.3)&(R.lat<mp[3]+.3); I=np.flatnonzero(s); d,q=cKDTree(np.c_[R.lon.ravel()[I]*c,R.lat.ravel()[I]]).query(np.c_[X.ravel()*c,Y.ravel()]); q=I[q]; j,i=q//R.L,q%R.L; dg=1/R.pm.mean()/111e3; rim=2 if k in 'ns' else 0
        ok=(d<.9*dg)&(j>=rim)&(i>=rim)&(j<R.Mm-rim)&(i<R.L-rim); ju,iu=j[ok],i[ok]; near[k]=(ok.reshape(X.shape),j,i,(max(ju.min()-2,0),min(ju.max()+3,R.Mm),max(iu.min()-2,0),min(iu.max()+3,R.L)))
    for n,(k,runs,title,lim) in enumerate(P):
        px,py=l+(n%nc)*(wp+gx),t+(n//nc)*(hp+gy); ax=fig.add_axes([px/W,1-(py+hp)/H,wp/W,hp/H]); ax.patch.set_alpha(0); ax.set_xlim(mp[:2]); ax.set_ylim(mp[2:]); ax.autoscale(False); lim=lim or F[k][2]; cm=F[k][1]
        R=RUN[runs[-1]]; dark='k' if k in('vort',) else 'w'; ax.contour(R.lon,R.lat,np.where(R.mask,R.h,0),levels=[100,200],colors=dark,linewidths=[.6,1],alpha=.65); 
        for k_ in [q for q in runs if q in 'ns'] if len(runs)>1 else []: R_=RUN[k_]; ax.plot(np.r_[R_.lon[0],R_.lon[:,-1],R_.lon[-1,::-1],R_.lon[::-1,0]],np.r_[R_.lat[0],R_.lat[:,-1],R_.lat[-1,::-1],R_.lat[::-1,0]],color=dark,lw=.9,alpha=.8)
        st=1 if mp[1]-mp[0]<6 else 2; xt=np.arange(np.ceil(mp[0]/st)*st,mp[1],st); yt=np.arange(np.ceil(mp[2]/st)*st,mp[3],st); ax.set_xticks(xt,[f'{-v:.0f}°W' for v in xt],fontsize=10); ax.set_yticks(yt,[f'{v:.0f}°N' for v in yt],fontsize=10); ax.set_title(title,loc='left',fontsize=13)
        for nm,lo,la,ha in(('Cape Hatteras',-75.53,35.25,'right'),('Cape Lookout',-76.53,34.6,'right'),('Cape Fear',-77.96,33.86,'right')):
            if mp[0]<lo<mp[1] and mp[2]<la<mp[3]: ax.plot(lo,la,'o',ms=3.5,mfc='w',mec='k',mew=.8); 
            if mp[1]-mp[0]<6 or nm!='Cape Lookout': ax.annotate(nm,(lo,la),xytext=(-7,9 if mp[1]-mp[0]<6 else 7),textcoords='offset points',ha=ha,fontsize=9.5,color='k',bbox=dict(boxstyle='square,pad=.12',fc='w',ec='none',alpha=.7))
        if mp[1]-mp[0]<6:
            for nm,lo,la in(('A6',-75.311,34.952),('A8',-75.682,34.571)): ax.plot(lo,la,'^',ms=6,mfc='w',mec='k',mew=.9); ax.annotate(nm,(lo,la),xytext=(7,-3),textcoords='offset points',fontsize=9.5,bbox=dict(boxstyle='square,pad=.1',fc='w',ec='none',alpha=.7))
        cb=fig.colorbar(ScalarMappable(Normalize(*lim),cm),cax=fig.add_axes([(px+wp+12)/W,1-(py+hp)/H,14/W,hp/H]),extend='both',extendfrac=.02); cb.set_label(F[k][3],fontsize=11); cb.ax.tick_params(labelsize=10)
        g=np.full((hp,wp,3),(214,214,210),'u1'); 
        for q in runs: ok,j,i,_=near[q]; l_=~RUN[q].mask.ravel()[j*RUN[q].L+i].reshape(X.shape)&ok; g[ok]=(214,214,210); g[l_]=(190,184,170)
        base[py:py+hp,px:px+wp]=g; pan.append((k,runs,lim,(cm(np.linspace(0,1,256))[:,:3]*255).astype('u1'),px,py))
    fig.canvas.draw(); rgba=np.asarray(fig.canvas.buffer_rgba()); fig.patch.set_alpha(0); fig.canvas.draw(); rgba=np.asarray(fig.canvas.buffer_rgba()).copy(); plt.close(fig)
    al=rgba[...,3].astype('u2'); on=np.nonzero(al); return dict(name=name,W=W,H=H,wp=wp,hp=hp,base=base,pan=pan,near=near,on=on,a=al[on][:,None],col=rgba[on][:,:3].astype('u2'),l=l)
FONT=os.path.join(matplotlib.get_data_path(),'fonts/ttf/DejaVuSans-Bold.ttf')
def frames(C,hours):
    """pictures for these hours (hours since 2000)"""
    need={}; got={}
    for k,runs,*_ in C['pan']:
        for q in runs: need.setdefault(q,set()).update(F[k][0])
    for q,names in need.items():
        R=RUN[q]; g={}
        for h in hours:
            if h in R.at: a,r=R.at[h]; g.setdefault(a,[]).append(r)
        got[q]={a:R.read(a,r,sorted(names),C['near'][q][3]) for a,r in g.items()}
    for h in hours:
        im=C['base'].copy()
        for k,runs,lim,lut,px,py in C['pan']:
            sub=im[py:py+C['hp'],px:px+C['wp']]
            for q in runs:
                R=RUN[q]
                if h not in R.at: continue
                a,r=R.at[h]; r0,o=got[q][a]; ok,j,i,b=C['near'][q]; z=field(R,k,o,r-r0,b); wm=R.mask.ravel()[j*R.L+i].reshape(ok.shape); w=ok&wm; sub[ok&~wm]=(190,184,170); e=w.ravel(); v=z[j[e]-b[0],i[e]-b[2]]; sub[w]=lut[np.clip((v-lim[0])/(lim[1]-lim[0])*255,0,255).astype('u1')]
        y,x=C['on']; im[y,x]=((C['col']*C['a']+im[y,x].astype('u2')*(255-C['a']))//255).astype('u1')
        p=Image.fromarray(im); ImageDraw.Draw(p).text((C['l'],10),(REF+dt.timedelta(hours=int(h))).strftime('%-d %B %Y  %H:00 UTC'),font=ImageFont.truetype(FONT,24),fill=(20,20,20)); yield np.asarray(p)
def enc(C,out,fps): return subprocess.Popen([imageio_ffmpeg.get_ffmpeg_exe(),'-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgb24','-s',f"{C['W']}x{C['H']}",'-r',str(fps),'-i','-','-c:v','libx264','-preset','medium','-crf','20','-pix_fmt','yuv420p','-threads','1','-f','mp4',out],stdin=subprocess.PIPE)
def part(a):
    n,hours,out,fps=a; p=enc(CUR,out,fps)
    for f in frames(CUR,hours): p.stdin.write(f.tobytes())
    p.stdin.close()
    if p.wait(): raise RuntimeError('ffmpeg failed on '+out)
    return n
def main():
    global RUN,CUR,M
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a=p.add_argument; a('out'); a('--nest',nargs=2); a('--parent',nargs=2); a('--inner',nargs=2,help='a 200 m run: makes the movies sounds, sounds_vorticity, sounds_temperature, nests_vorticity and nests_temperature instead'); a('--only',default=''); a('--jobs',type=int,default=16); a('--still',default=''); a('--days',nargs=2,help='other first and last time for all movies'); o=p.parse_args()
    os.makedirs(o.out,exist_ok=True); M=M2 if o.inner else M; names=[x for x in o.only.split(',') if x] or list(M); bad=[x for x in names if x not in M]
    if bad: raise SystemExit('STOP: no movie called '+', '.join(bad)+'. Choose from '+', '.join(M))
    RUN={q:Run(*x,day(W0),day(W1)) for q,x in(('n',o.nest),('p',o.parent),('s',o.inner)) if x}; top='s' if o.inner else 'n'; print('hours found: '+', '.join(f"{dict(n='600 m',p='2 km',s='200 m')[q]} {len(v.at)}" for q,v in RUN.items()),flush=True)
    if o.inner and not o.days: q=sorted(RUN['s'].at); o.days=[(REF+dt.timedelta(hours=x)).isoformat() for x in(q[0],q[-1])]
    for name in names:
        f=f'{o.out}/{name}.mp4'; t=time.time()
        if os.path.exists(f) and not o.still: print(name,'exists, skipped'); continue
        CUR=setup(name); _,_,a0,a1,ev,fps,*_=M[name]; a0,a1=o.days or (a0,a1); h=list(range(round(day(a0)*24),round(day(a1)*24)+1,ev))
        if o.still: q=round(day(o.still)*24); Image.fromarray(next(frames(CUR,[q]))).save(f'{o.out}/{name}.png'); print(name,'still',CUR['W'],'x',CUR['H']); continue
        miss=sum(x not in RUN[top].at for x in h)
        if miss: print(f'  note: {miss} of {len(h)} times are missing in the finest run; a coarser one shows there')
        with tempfile.TemporaryDirectory(dir=o.out) as d:
            G={}
            for x in h: G.setdefault((x-1)//24,[]).append(x)      # one day per piece: records 1:00 to 24:00 share a file
            J=[(n,v,f'{d}/{n:04d}.mp4',fps) for n,v in enumerate(G.values())]
            with Pool(o.jobs) as pool: list(pool.imap_unordered(part,J))
            open(d+'/list','w').writelines(f"file '{j[2]}'\n" for j in J); subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(),'-y','-loglevel','error','-f','concat','-safe','0','-i',d+'/list','-c','copy','-movflags','+faststart',d+'/all.mp4'],check=True); shutil.move(d+'/all.mp4',f)
        print(f'{name}: {len(h)} frames, {len(h)/fps:.0f} s, {CUR["W"]} x {CUR["H"]}, {os.path.getsize(f)/1e6:.0f} MB, made in {(time.time()-t)/60:.1f} min',flush=True)
    print('MOVIES DONE')
if __name__=='__main__': main()
