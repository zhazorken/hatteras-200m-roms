import glob,re,sys,json,numpy as np; from netCDF4 import Dataset
B=10; f0=8.3e-5; OUT={}
def L(c,k): return [Dataset(x) for x in sorted(glob.glob(f'r_{c}/out/r_{c}_{k}.*.nc')) if not re.search(r'\.\d\.nc$',x)]
def cat(c,k,v): return np.concatenate([np.ma.filled(d[v][:],0) for d in L(c,k)])
def one(c):
    g=Dataset(f'v_{c}/grd.nc'); h=g['h'][:].data; dx=1/float(g['pm'][0,0]); b=int(round(B*400/dx)); I=np.zeros(h.shape,bool); I[b:-b,b:-b]=True; N=32
    s=(np.arange(N+1)-N)/N; C=(np.exp(2*(1-np.cosh(5*s))/(np.cosh(5)-1))-1)/(1-np.exp(-2)); z=(300*s[:,None,None]+h*C[:,None,None])/(300+h)*h; Hz=np.diff(z,axis=0)
    U,V,T,t=[cat(c,'rnd',v) for v in('u_surf','v_surf','t_surf','ocean_time')]; Z=(np.diff(V,axis=2)-np.diff(U,axis=1))/dx/f0; S=np.s_[:,b:-b,b:-b]; day=(t-t[0])/86400+1/24; last=day>2
    D=cat(c,'his','gsdye'); th=(cat(c,'his','ocean_time')-t[0])/86400+1/24; h0=Dataset('v_base/grd.nc')['h'][:].data; h0=h0 if h0.shape==h.shape else h; sh=I&(h0<100); inv=(D*Hz*sh).sum((1,2,3))/(Hz*sh).sum()
    W=cat(c,'his','w'); W=W if W.shape[1]==N else .5*(W[:,1:]+W[:,:-1]); zr=.5*(z[1:]+z[:-1]); k=np.abs(zr+30).argmin(0); w=np.take_along_axis(W,k[None,None],1)[:,0][:,I]; lw=th>2
    return dict(rms_zeta=float(Z[S][last].std()),frac_gt1=float((Z[S][last]>1).mean()),speed=float(np.sqrt((U[:,1:,:-1][S][last]**2+V[:,:-1,1:][S][last]**2).mean()) if 0 else np.sqrt((U[:,b:-b,b:-b][last]**2).mean()+(V[:,b:-b,b:-b][last]**2).mean())),w30=float(np.sqrt((w[lw]**2).mean())*86400),sst=float(T[:,I][last].mean()),dye_shelf0=float(inv[0]),dye_shelf3=float(inv[-1])),T[last].mean(0),inv,th,Z[-1]
if __name__=='__main__':
    R={}; bT=None; P={}
    for c in sys.argv[1:]:
        R[c],Tm,inv,th,Z=one(c); 
        if c=='base': bT=Tm; bT24=cat('base','rnd','t_surf')
        if bT is not None and Tm.shape==bT.shape: R[c]['dT_rms']=float(np.sqrt(((Tm-bT)[B:-B,B:-B]**2).mean()))
        P.update({c+'_inv':inv,c+'_th':th,c+'_Z':Z,c+'_T':Tm}); print(c,{k:round(v,4) for k,v in R[c].items()})
    json.dump(R,open('metrics.json','w'),indent=1); np.savez('fields.npz',**P)
