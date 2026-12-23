"""Edge data on levels 6,6,250 with T linear in depth and a sheared current must arrive on 5,2,300 levels unchanged in depth."""
import subprocess,sys,numpy as np; from netCDF4 import Dataset
g=Dataset(sys.argv[1]); h=g['h'][:].data; M,L=h.shape
def z(h,N,ts,tb,hc,w=False): s=(np.arange(N+1)-N)/N if w else (np.arange(1,N+1)-N-.5)/N; c=(1-np.cosh(ts*s))/(np.cosh(ts)-1); c=(np.exp(tb*c)-1)/(1-np.exp(-tb)); return h*(hc*s[:,None]+h*c[:,None])/(hc+h)
def make(fn,N,par):
    d=Dataset(fn,'w')
    for k,v in dict(bry_time=1,s_rho=N,eta_rho=M,eta_v=M-1).items(): d.createDimension(k,v)
    q=d.createVariable('bry_time','f8',('bry_time',)); q[:]=1; H=h[:,-1]; Hu=h[:,-2:].mean(1); F=lambda x:20+x/50
    hz=np.diff(z(Hu,N,*par,True),axis=0); U=.5*np.exp(z(Hu,N,*par)/200)
    for n,dm,a in(('zeta_east',('eta_rho',),0),('temp_east',('s_rho','eta_rho'),F(z(H,N,*par))),('u_east',('s_rho','eta_rho'),U),('ubar_east',('eta_rho',),(U*hz).sum(0)/hz.sum(0))): q=d.createVariable(n,'f8',('bry_time',)+dm); q[:]=a
    d.theta_s,d.theta_b,d.hc=par; d.close()
make('/tmp/e1.nc',100,(6.,6.,250.)); print(subprocess.run([sys.executable,'../tools/prep/edge_levels.py',sys.argv[1],'/tmp/e1.nc','/tmp/e2.nc','60','5','2','300'],capture_output=True,text=True)); d=Dataset('/tmp/e2.nc'); H=h[:,-1]; Hu=h[:,-2:].mean(1); zc=z(H,60,5,2,300)
naive=Dataset('/tmp/e1.nc')['temp_east'][0].data; print('T error after move %.4f C; without it (same level numbers, N=100) %.2f C'%(abs(d['temp_east'][0]-(20+zc/50))[1:].max(),abs(naive-(20+z(H,100,5,2,300)/50)).max())); print('u error %.4f m/s'%abs(d['u_east'][0]-.5*np.exp(z(Hu,60,5,2,300)/200)).max())
