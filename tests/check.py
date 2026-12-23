"""Does each feature give the right answer? Prints one line per check."""
import glob,re,numpy as np
from netCDF4 import Dataset
G=9.81
def f(c,k): return [Dataset(p) for p in sorted(glob.glob(f'c_{c}/out/*_{k}.*.nc')) if not re.search(r'\.\d\.nc$',p)]
def cat(c,k,v): return np.ma.filled(np.ma.concatenate([d[v][:] for d in f(c,k)]),0.)
g=Dataset('inp/grd.nc'); h=g['h'][:].data; m=g['mask_rho'][:].data; mu=m[:,1:]*m[:,:-1]; mv=m[1:]*m[:-1]; DX=1000.
def zw(z0,N=20,w=True):
    s=(np.arange(N+1)-N)/N if w else (np.arange(1,N+1)-N-.5)/N; c=(np.exp(2*(1-np.cosh(5*s))/(np.cosh(5)-1))-1)/(1-np.exp(-2)); q=(300*s[:,None,None]+h*c[:,None,None])/(300+h); return z0+(z0+h)*q
def say(n,t,ok): print(('PASS ' if ok else 'LOOK ')+f'{n:10s} '+t)
def rst(c): return f(c,'rst')[-1]
b=rst('base')
for c in('avg2','uvbudget','tsbudget','pflux','zslice','surface','floats2','dye'):
    try: r=rst(c)
    except IndexError: print('no',c); continue
    d=max(abs(np.ma.filled(r[v][-1],0)-np.ma.filled(b[v][-1],0)).max() for v in('zeta','u','v','temp','salt')); say(c,f'solution change vs base run: {d:.1e}',d==0)
d=f('rivers','his')[-1]; ub=d['ubar'][-1].data; z=d['zeta'][-1].data; H=.5*((h+z)[:,1:]+(h+z)[:,:-1]); Q=[(ub*H)[j,6]*DX for j in(39,40,41)]; say('rivers','discharge through the mouth %.1f m3/s (asked for 500); surface S at mouth %.2f, base %.2f'%(sum(Q),d['salt'][-1,-1,40,7],f('base','his')[-1]['salt'][-1,-1,40,7]),abs(sum(Q)-500)<10)
t=cat('tides','his','ocean_time'); z=cat('tides','his','zeta')-cat('basel','his','zeta')[:len(t)]; om=2*np.pi/(12.4206*3600); A=np.c_[np.cos(om*t),np.sin(om*t),np.ones(len(t))][6:]
for n,(j,i) in dict(east_edge=(40,63),mid_shelf=(40,25)).items():
    c,*_=np.linalg.lstsq(A,z[6:,j,i],rcond=None); say('tides',f'{n}: amplitude {np.hypot(*c[:2]):.3f} m, phase lag {np.degrees(np.arctan2(c[1],c[0])):.1f} deg (forced with 0.500 m, 0 deg)',abs(np.hypot(*c[:2])-.5)<.1)
v1,v0=[cat(c,'his','vbar')[-1] for c in('tidepot','baseshort')]; dv=(v1-v0)[30:50,50].mean(); tt=cat('tidepot','his','ocean_time')[0]; ex=G*.1/80e3*np.cos(om*(tt+90))*180; say('tidepot',f'velocity after 3 min {dv*1e3:.3f} mm/s, expected {ex*1e3:.3f}',abs(dv/ex-1)<.1)
d=f('dye','his')[-1]; s=(d['gsdye'][-1]+d['shelfdye'][-1]).data; w=m>0; say('dye',f'two dyes add to 1 within {abs(s[:,w]-1).max():.1e}; dye range {d["gsdye"][-1].data[:,w].min():.3f} to {d["gsdye"][-1].data[:,w].max():.3f}',abs(s[:,w]-1).max()<1e-6)
d=f('surface','rnd')[-1]; e=f('surface','his')[-1]; k=list(np.round(e['ocean_time'][:])).index(round(float(d['ocean_time'][0]))) ; x=max(abs(d[a][0]-e[b_][k][-1]).max() for a,b_ in(('u_surf','u'),('t_surf','temp'),('s_surf','salt'))); say('surface',f'matches the 3-D top level within {x:.1e}',x<1e-5)
d=f('zslice','zsl')[-1]; e=f('zslice','his')[-1]; k=list(np.round(e['ocean_time'][:])).index(round(float(d['ocean_time'][-1]))); z0=e['zeta'][k].data; zr=zw(z0,w=False)-z0; T=e['temp'][k].data; dep=d['depth'][:]; err=[]
for q,D in enumerate(dep):
    for i in(20,45,60):
        if h[40,i]>-D+5 and D<zr[-1,40,i]: err.append(abs(np.interp(D,zr[:,40,i],T[:,40,i])-d['temp'][-1,q,40,i]))
say('zslice',f'depths {np.array(dep)}; vs own interpolation: max {max(err):.3f} C',max(err)<.3)
e=f('avg','his'); T=np.concatenate([x['temp'][:] for x in e]); a=f('avg','avg')[0]['temp'][0]; x=abs(T[0:60].mean(0)-a).max(); say('avg',f'hourly mean vs mean of 60 steps: {x:.1e} C ({len(T)} records)',x<1e-3)
# heat budget: d(Hz T)/dt = -div(flux)
d=f('tsbudget','dia')[-1]; e=f('tsbudget','his')[0]; zz=[e['zeta'][k].data for k in(1,2)]; C=[np.diff(zw(zz[k]),axis=0)*e['temp'][k+1].data for k in(0,1)]; lhs=((C[1]-C[0])/3600)[:,1:-1,1:-1]
fx=d['temp_advx'][1].data+d['temp_mixx'][1].data; fy=d['temp_advy'][1].data+d['temp_mixy'][1].data; fz=d['temp_advz'][1].data+d['temp_mixz'][1].data
ii=np.s_[:,20:60,20:55]; best=None
for sc in(1,1/DX,1/DX**2):
    rhs=-(np.diff(fx,axis=2)[:,1:-1]+np.diff(fy,axis=1)[:,:,1:-1])*sc
    for sz in(1,-1,1/DX**2,-1/DX**2):
        r=rhs-sz*np.diff(fz,axis=0)[:,1:-1,1:-1]; q=np.sqrt(np.mean((r-lhs)[ii]**2))/np.sqrt(np.mean(lhs[ii]**2)); best=min(best or (9e9,),(q,sc,sz))
say('tsbudget',f'heat budget residual {best[0]:.1e} of the tendency (horizontal scale {best[1]:.0e}, vertical {best[2]:.0e})',best[0]<.02)
d=f('uvbudget','dia')[-1]; e=f('uvbudget','his')[0]; 
def Hu(z): q=np.diff(zw(z),axis=0); return .5*(q[:,:,1:]+q[:,:,:-1])
def Hv(z): q=np.diff(zw(z),axis=0); return .5*(q[:,1:]+q[:,:-1])
for c,HH,sl in(('u',Hu,np.s_[:,20:60,20:55]),('v',Hv,np.s_[:,20:60,20:55])):
    L=(HH(e['zeta'][2].data)*e[c][2].data-HH(e['zeta'][1].data)*e[c][1].data)/3600; names=[x for x in d.variables if x[:2]==c+'_']; tm={x:d[x][1].data for x in names}; main=[x for x in names if x[2:] not in('zxb','zyb','dzb','dis')]
    S=sum(tm[x] for x in main); rm=lambda a:np.sqrt(np.mean(a[sl]**2)); say('uvbudget',f'{c}: residual {rm(S-L)/rm(L):.2e} of tendency; with dis {rm(S+tm[c+"_dis"]-L)/rm(L):.2e}; '+' '.join(f'{x[2:]} {rm(tm[x])/rm(L):.2g}' for x in names),rm(S-L)/rm(L)<.05)
p=f('floats','part')[-1]; P=p['particles'][:]; t=p['ocean_time'][:]; a,b_=P[1],P[2]; print('floats raw',P.shape,np.ma.count(P[-1][0]),a[:,:3])
s_=f('bulk','sflx'); print('bulk',[ (v,s_[0][v].shape,round(float(s_[0][v][3:,40,50].mean()),4),getattr(s_[0][v],'units','')) for v in s_[0].variables if s_[0][v].ndim==3] if s_ else 'no flux file')
e=f('bulk','his'); print('bulk SST at one point',[round(float(x),2) for d in e for x in d['temp'][::6,-1,40,50]])
