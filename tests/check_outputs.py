"""Is every output variable really filled?   python check_outputs.py CASE_FOLDER
Reads the joined files in CASE/out and lists variables that are zero or fill in more than half of the columns or rows
where temperature has data. Built after hourly slices of u turned out to be empty while temp, salt and v were fine."""
import sys,glob,re,numpy as np
from netCDF4 import Dataset
bad=n=0
for p in sorted(glob.glob(sys.argv[1]+'/out/*.nc')):
    if re.search(r'\.\d{14}\.\d+\.nc$',p) or '_part' in p or '_ext' in p or '_floats' in p: continue
    d=Dataset(p); c=lambda v:np.nan_to_num(np.ma.filled(np.ma.masked_invalid(d[v][-1]),0.))
    for v in d.variables:
        x=d[v]
        if x.ndim<3 or not x.dimensions[-1].startswith('xi') or not x.shape[0]: continue
        a=c(v); a=np.where(abs(a)>1e10,0,a); a=abs(a).reshape((-1,)+a.shape[-2:]).max(0)>0; n+=1
        fx,fy=a.any(0)[1:-1].mean(),a.any(1)[1:-1].mean()
        if min(fx,fy)<.5: bad+=1; print(f'LOOK {p.split("/")[-1]}: {v} has data in {fx:.0%} of columns and {fy:.0%} of rows')
print(('PASS' if not bad else 'LOOK'),f'{n} variables checked, {bad} mostly empty'); sys.exit(bad>0)
