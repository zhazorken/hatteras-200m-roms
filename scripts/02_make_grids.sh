#!/bin/bash
# Builds nc600_grd.nc, nc200_grd.nc, mid200_grd.nc and the files that tell each parent where to save edge data.
set -e; source "$(dirname "$0")/env.sh"; mkdir -p "$WORK/grids"; cd "$WORK/grids"
HMIN=${HMIN:-8} python "$HATTERAS_REPO/tools/prep/make_grids.py" "$GRID_2KM" "$GRID_600" $SRTM15
[ -n "$SRTM15" ] || echo "NOTE: provisional depths from the 2 km grid. Set SRTM15 for real ones."
python - <<'PY'
# one file with the edge points of both 200 m grids
from netCDF4 import Dataset
o=Dataset('edata_600m_both.nc','w',format='NETCDF3_64BIT_OFFSET')
for f in('edata_600m_to_200m.nc','edata_600m_to_mid200.nc'):
    d=Dataset(f)
    for k,v in d.dimensions.items():
        if k not in o.dimensions: o.createDimension(k,len(v))
    for k,v in d.variables.items():
        q=o.createVariable(k,v.dtype,v.dimensions); q.setncatts({a:v.getncattr(a) for a in v.ncattrs()}); q[:]=v[:]
o.close(); print('edata_600m_both.nc written')
PY
