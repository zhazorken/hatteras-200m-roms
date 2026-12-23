#!/usr/bin/env python3
"""Surface forcing from CONUS404 (4 km hourly WRF, Oct 1979 - Sep 2024) for a nest grid.
  python conus404.py GRID.nc OUT.nc 2018-05-01 2018-05-11 [--src local.nc | store.zarr | https://...]
Default source: the public USGS store. Streaming needs: pip install xarray zarr fsspec aiohttp
Covers the 600 m and 200 m Hatteras grids, not all of the 2 km grid: use ERA5 there.
Values come from over-water cells only (nearest water cell where a point has none), so land air does not leak
onto the shelf. Winds are rotated twice: WRF grid to east/north, then to the ROMS grid. Temperature and humidity are
at 2 m: keep make_case.py's --tq-height 2."""
import argparse,warnings,numpy as np
from netCDF4 import Dataset
from scipy.ndimage import map_coordinates,distance_transform_edt
warnings.filterwarnings('ignore'); URL='https://usgs.osn.mghpcc.org/hytest/conus404/conus404_hourly.zarr'
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
for a in('grid','out','start','end'): p.add_argument(a)
p.add_argument('--src',default=URL)
def lcc(lon,lat):
    r=np.radians; a,b,c=r(30.),r(50.),r(39.100006); T=lambda q:np.tan(np.pi/4+q/2); n=np.log(np.cos(a)/np.cos(b))/np.log(T(b)/T(a)); rho=lambda q:6370e3*np.cos(a)*T(a)**n/n/T(q)**n; t=n*r(lon+97.9); return rho(r(lat))*np.sin(t),rho(c)-rho(r(lat))*np.cos(t)
def qsat_e(td): return 6.112*np.exp(17.67*td/(td+243.5))      # hPa, Bolton 1980
def main():
    import xarray as xr
    o=p.parse_args(); g=Dataset(o.grid); lo=(np.asarray(g['lon_rho'][:],float)+180)%360-180; la=np.asarray(g['lat_rho'][:],float); ang=np.asarray(g['angle'][:],float)
    z=o.src.rstrip('/').endswith('.zarr'); d=xr.open_zarr(o.src,consolidated=True) if z else xr.open_dataset(o.src); t0,t1=[np.datetime64(x) for x in(o.start,o.end)]; h=np.timedelta64(1,'h'); d=d.sel(time=slice(t0-2*h,t1+2*h))
    tt=d['time'].values
    if len(tt)<4 or tt[0]>t0-2*h or tt[-1]<t1+h: raise SystemExit(f'source covers {tt[:1]} to {tt[-1:]}; two hours before the start and one after the end are needed')
    if (np.diff(tt)!=h).any(): raise SystemExit('source has gaps: hourly records needed')
    X,Y=lcc(np.asarray(d['lon'],float),np.asarray(d['lat'],float)); dx=np.diff(X,axis=1).mean(); dy=np.diff(Y,axis=0).mean()
    assert abs(np.diff(X,axis=1)-dx).max()<60 and abs(np.diff(Y,axis=0)-dy).max()<60,'source grid is not the CONUS404 projection'
    x,y=lcc(lo,la); i=(x-X[0,0])/dx; j=(y-Y[0,0])/dy
    if i.min()<1 or j.min()<1 or i.max()>X.shape[1]-2 or j.max()>X.shape[0]-2: raise SystemExit('grid leaves the CONUS404 area: use ERA5 for this grid')
    a,b,c,e=max(int(j.min())-8,0),int(j.max())+9,max(int(i.min())-8,0),int(i.max())+9; d=d[['U10','V10','T2','TD2','PSFC','PREC_ACC_NC','ACSWDNB','ACSWUPB','ACLWDNB','LANDMASK','COSALPHA','SINALPHA']].isel(y=slice(a,b),x=slice(c,e)).load(); j=j-a; i=i-c; S=lambda n:d[n].isel(time=0) if 'time' in d[n].dims else d[n]
    land=np.asarray(S('LANDMASK'))>.5; nn=tuple(distance_transform_edt(land,return_distances=False,return_indices=True)) if land.any() and not land.all() else None
    def H(f):
        f=np.asarray(f,float)
        if nn is not None: f=f[nn]
        return map_coordinates(f,[j,i],order=1,mode='nearest')
    ca,sa=np.asarray(S('COSALPHA'),float),np.asarray(S('SINALPHA'),float); cg,sg=np.cos(ang),np.sin(ang); T=(tt-np.datetime64('2000-01-01'))/np.timedelta64(1,'D')
    M,L=lo.shape; n=len(tt)-1; w=Dataset(o.out,'w',format='NETCDF3_64BIT_OFFSET'); w.createDimension('time',None); w.createDimension('eta_rho',M); w.createDimension('xi_rho',L)
    q=w.createVariable('time','f8',('time',)); q.units='days'; q[:]=T[1:]; q=w.createVariable('rad_time','f8',('time',)); q.units='days'; q[:]=T[1:]-.5/24
    V={k:w.createVariable(k,'f4',('time','eta_rho','xi_rho')) for k in('uwnd','vwnd','Tair','qair','rain','lwrad','swrad')}
    for k,u in dict(uwnd='m/s',vwnd='m/s',Tair='degrees C',qair='kg/kg',rain='cm/day',lwrad='W/m^2',swrad='W/m^2').items(): V[k].units=u
    w.source='CONUS404 '+o.src; pre=None
    for k in range(len(tt)):
        r=d.isel(time=k).load(); G=lambda v:np.asarray(r[v],float); A=(G('ACSWDNB'),G('ACSWUPB'),G('ACLWDNB'))
        if pre is not None:
            u,v=G('U10'),G('V10'); ue,vn=H(u*ca-v*sa),H(v*ca+u*sa); V['uwnd'][k-1]=ue*cg+vn*sg; V['vwnd'][k-1]=vn*cg-ue*sg
            V['Tair'][k-1]=H(G('T2')-273.15); ev=qsat_e(G('TD2')-273.15); V['qair'][k-1]=H(.622*ev/(G('PSFC')/100-.378*ev)); V['rain'][k-1]=np.maximum(H(G('PREC_ACC_NC')*2.4),0)
            sd,su,ld=[(q+1e9*(q<-5e8))/3600 for q in(x-y for x,y in zip(A,pre))]; V['swrad'][k-1]=np.maximum(H(sd-su),0); V['lwrad'][k-1]=H(ld)
        pre=A
        if k%24==0: print(str(tt[k])[:13],flush=True)
    w.close(); print('wrote',o.out,n,'records; over-water source cells: %.0f%%'%(100*(~land).mean()))
if __name__=='__main__': main()
