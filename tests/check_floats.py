import numpy as np
from netCDF4 import Dataset
P=[];h=Dataset('inp/grd.nc'); H=h['h'][:]; m=h['mask_rho'][:]; vol=float((H*m)[1:-1,1:-1].sum()*1e6)
for r in(0,1):
    d=Dataset(f'c_floats/out/c_floats_part.20180506000000.{r}.nc'); t=d['ocean_time'][:].data; P.append(np.ma.filled(d['particles'][:],np.nan))
P=np.concatenate(P,2); n=np.isfinite(P[:,0]).sum(1); print('floats alive',n,'expected',round(vol*1e-9))
e=0;D=[]
for k in range(len(t)-1):
    a={P[k,0,q]:P[k,:,q] for q in range(P.shape[2]) if P[k,0,q]>0}; b={P[k+1,0,q]:P[k+1,:,q] for q in range(P.shape[2]) if P[k+1,0,q]>0}
    for i in set(a)&set(b): D.append(((b[i][1]-a[i][1])*1000/(t[1]-t[0]),(b[i][2]-a[i][2])*1000/(t[1]-t[0]),.5*(a[i][4]+b[i][4]),.5*(a[i][5]+b[i][5])))
D=np.array(D); print(len(D),'pairs; rms (displacement/time - carried velocity) u %.4f v %.4f m/s; rms speed %.3f; corr v %.4f'%(np.sqrt(np.nanmean((D[:,0]-D[:,2])**2)),np.sqrt(np.nanmean((D[:,1]-D[:,3])**2)),np.sqrt(np.nanmean(D[:,3]**2)),np.corrcoef(D[:,1],D[:,3])[0,1]))
E=Dataset('c_floats/out/c_floats_his.20180506000000.nc'); k=4; v=np.ma.filled(E['v'][k],0); x,y,z,vv=P[k,1],P[k,2],P[k,3],P[k,5]; ok=np.isfinite(x)&(P[k,0]>0); print('x',np.nanmin(x[ok]),np.nanmax(x[ok]),'y',np.nanmin(y[ok]),np.nanmax(y[ok]),'k',np.nanmin(z[ok]),np.nanmax(z[ok]))
from scipy.ndimage import map_coordinates as mc
vi=mc(v,[z[ok]-.5,y[ok]-.5,x[ok]],order=1,mode='nearest'); 
for off in(0,.5): vi=mc(v,[z[ok]-.5,y[ok]-off,x[ok]+.5-off],order=1,mode='nearest'); print('carried v vs field, offset',off,np.sqrt(np.mean((vi-vv[ok])**2)))
ij=np.round(x[ok]).astype(int),np.round(y[ok]).astype(int)
R=[]
for k in range(len(t)-1):
    a={P[k,0,q]:P[k,:,q] for q in range(P.shape[2]) if P[k,0,q]>0}; b={P[k+1,0,q]:P[k+1,:,q] for q in range(P.shape[2]) if P[k+1,0,q]>0}
    tags=P[k,0][np.isfinite(P[k,0])]; dup=len(tags)-len(set(tags))
    for i in set(a)&set(b): R.append((k,i,a[i][1],a[i][2],a[i][3],b[i][2],(b[i][2]-a[i][2])*1000/1800,a[i][5],b[i][5]))
R=np.array(R); er=R[:,6]-.5*(R[:,7]+R[:,8]); w=np.argsort(-abs(er))[:12]; np.set_printoptions(precision=3,suppress=True,linewidth=150); print('dup tags',dup); print(R[w]); print('count >0.05:',(abs(er)>.05).sum(),'by record',np.bincount(R[abs(er)>.05][:,0].astype(int)),'rms without first record',np.sqrt(np.mean(er[R[:,0]>0]**2)))
