"""Runs prep/make_forcing.py on fake raw files with the SAL helper file replaced by zeros."""
import sys,xarray as xr,numpy as np,runpy; import roms_tools.datasets.lat_lon_datasets as m
h=xr.open_dataset('raw/h.nc'); s=h.copy(deep=True); s['hRe']*=0; s.to_netcdf('raw/sal0.nc'); m.download_sal_data=lambda f:'raw/sal0.nc'
import roms_tools.setup.bgc_model as b
b._load_river_defaults=lambda:{k:(17. if k=='temp' else 1. if k=='salt' else 0.) for k in b.BGCMarbl.TRACER_NAMES}
sys.argv=['make_forcing.py']+sys.argv[1:]; runpy.run_path('../tools/prep/make_forcing.py',run_name='__main__')
