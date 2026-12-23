"""Break a good case nine ways; the checker must object to each."""
import json,os,shutil,subprocess,numpy as np
from netCDF4 import Dataset
S='c_real'
def t(name,f):
    shutil.rmtree('c_bad',ignore_errors=True); shutil.copytree(S,'c_bad',ignore=lambda d,n:[x for x in n if d.endswith('out') or x in('Compile','input_data') or x.endswith(('.0.nc','.1.nc'))]); f('c_bad/')
    r=subprocess.run(['python3','../tools/check_case.py','c_bad'],capture_output=True,text=True); p=[l for l in r.stdout.splitlines() if l.startswith('PROBLEM')]; print(('caught ' if r.returncode==1 and p else 'MISSED ')+name,'|',p[0][9:150] if p else r.stdout[-200:]+r.stderr[-300:])
def ed(f,v,g):
    def h(c):
        with Dataset(c+'input/'+f,'a') as d: d[v][:]=g(np.asarray(d[v][:],float))
    return h
def js(k,x):
    def h(c): q=json.load(open(c+'case.json')); q[k]=x; json.dump(q,open(c+'case.json','w'))
    return h
t('air temperature in kelvin',ed('bulk.nc','Tair',lambda x:x+273.15)); t('humidity in g/kg',ed('bulk.nc','qair',lambda x:x*1000)); t('boundary file ends too early',js('steps',99999)); t('boundary time in seconds',ed('bry.nc','bry_time',lambda x:x*86400))
t('fast step too long',js('ndtfast',5)); t('river cell in the water',ed('river.nc','river_index',lambda x:np.roll(x,3,1))); t('missing tide file',lambda c:os.remove(c+'input/tide.nc')); t('land mask mismatch (0 C on wet points)',ed('ini.nc','temp',lambda x:np.where(np.arange(x.shape[-1])<12,0,x))); t('zeros on the boundary',ed('bry.nc','temp_south',lambda x:x*0)); t('initial file for other levels',js('N',30))
def dy(c): q=json.load(open(c+'case.json')); q['features'].append('dye'); json.dump(q,open(c+'case.json','w'))
t('dyes on, inputs lack them',dy); t('NaN in wind',ed('bulk.nc','uwnd',lambda x:np.where(x>-99,np.nan,x)))
shutil.rmtree('c_bad')
