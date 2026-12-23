"""Do floats stay uniformly spread by volume, and do they carry the water they started in?"""
import sys,glob,numpy as np
from netCDF4 import Dataset
from scipy.ndimage import map_coordinates as mc
c,ini=sys.argv[1:3]; g=Dataset(ini); h=np.asarray(g['h'][:],float); m=np.asarray(g['mask_rho'][:])>0; dx=1/float(g['pm'][0,0]); ppm=float(sys.argv[3]); L=[]
for f in sorted(glob.glob(f'{c}/out/*_part.*.[01].nc')): d=Dataset(f); L.append(np.ma.filled(d['particles'][:,:7],np.nan)); t=d['ocean_time'][:].data
n=max(p.shape[2] for p in L); P=np.concatenate([np.pad(p,((0,0),(0,0),(0,n-p.shape[2])),constant_values=np.nan) for p in L],2)
N=int(sys.argv[4]); s=(np.arange(N+1)-N)/N; C=(np.exp(2*(1-np.cosh(5*s))/(np.cosh(5)-1))-1)/(1-np.exp(-2)); Z=lambda s_,C_:h*(300*s_+h*C_)/(300+h); Hz=np.array([Z(s[k+1],C[k+1])-Z(s[k],C[k]) for k in range(N)])
V=(Hz*m)[:,1:-1,1:-1].sum((1,2))*dx*dx*ppm; b=np.array_split(np.arange(N),5); print('expected per fifth of levels',[round(V[q].sum()) for q in b],'total',round(V.sum()))
for r in np.linspace(0,len(t)-1,5).astype(int): z=P[r,3]; z=z[np.isfinite(z)]; print('h %.1f'%((t[r]-t[0])/3600),[int(((z>=q[0])&(z<q[-1]+1)).sum()) for q in b],len(z))
H=[Dataset(f) for f in sorted(glob.glob(f'{c}/out/*_his.*.nc')) if not f[:-3].endswith(('.0','.1'))]; ht=np.concatenate([d['ocean_time'][:] for d in H]); idx=[(d,k) for d in H for k in range(len(d['ocean_time']))]
def samp(v,r,T):
    q=int(np.argmin(abs(ht-T))); assert abs(ht[q]-T)<61; d,k=idx[q]; return mc(np.ma.filled(d[v][k],0),[np.clip(P[r,3]-.5,0,N-1),P[r,2]+.0,P[r,1]+.0],order=1,mode='nearest')
rs=[r for r in range(len(t)) if abs(ht-t[r]).min()<61 and r>0]; r0,r1=rs[0],rs[-1]; A={P[r0,0,i]:i for i in range(n) if P[r0,0,i]>0}; B={P[r1,0,i]:i for i in range(n) if P[r1,0,i]>0}; K=sorted(set(A)&set(B)); a,b_=[A[k] for k in K],[B[k] for k in K]
for v in('temp','salt'):
    x,y=samp(v,r0,t[r0])[a],samp(v,r1,t[r1])[b_]; ok=(x!=0)&(y!=0); print(f'{v} along floats over {(t[r1]-t[r0])/3600:.0f} h: median |change| {np.median(abs(x-y)[ok]):.4f}, 95th pct {np.percentile(abs(x-y)[ok],95):.3f} (spread between floats {x[ok].std():.2f}), {ok.sum()} floats')
