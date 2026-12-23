#!/usr/bin/env python3
"""Cuts the Cape Hatteras box out of the 2 km daily averages (reads only; writes one small file here).
Run:  python cut_hatteras_box.py"""
import glob, os
import numpy as np
from netCDF4 import Dataset
SRC = os.path.expanduser("~/Desktop/DesktopOct/NSF25OCE/eastcoast_avg.2018050*.nc")
J0, J1, I0, I1 = 538, 593, 195, 249
files = sorted(glob.glob(SRC))
assert files, "No files match " + SRC
out = Dataset("hatteras_box_3d.nc", "w")
out.j0, out.i0 = J0, I0
cut = dict(zeta=(J1, I1), temp=(J1, I1), salt=(J1, I1), u=(J1, I1 - 1), v=(J1 - 1, I1))
n = 0
for f in files:
    try:
        d = Dataset(f)
        t = np.array(d["ocean_time"][:])
        part = {k: np.ma.filled(d[k][..., J0:j, I0:i], 0.0) for k, (j, i) in cut.items()}
    except Exception as e:
        print("skipped", os.path.basename(f), "-", e)
        continue
    if n == 0:
        out.createDimension("time", None)
        out.createDimension("s", part["temp"].shape[1])
        for a in ("theta_s", "theta_b", "hc"):
            if a in d.ncattrs():
                setattr(out, a, float(np.ravel(getattr(d, a))[0]))
        for name, size in (("y", J1 - J0), ("x", I1 - I0), ("yv", J1 - J0 - 1), ("xu", I1 - I0 - 1)):
            out.createDimension(name, size)
        out.createVariable("ocean_time", "f8", ("time",))
        for k in cut:
            hz = ("yv" if k == "v" else "y", "xu" if k == "u" else "x")
            out.createVariable(k, "f4", ("time",) + (() if k == "zeta" else ("s",)) + hz, zlib=True, complevel=4, shuffle=True)
    for r in range(len(t)):
        out["ocean_time"][n] = t[r]
        for k in cut:
            out[k][n] = part[k][r]
        n += 1
    print("done", os.path.basename(f))
out.close()
print(n, "records ->", os.path.abspath("hatteras_box_3d.nc"), round(os.path.getsize("hatteras_box_3d.nc") / 1e6), "MB")
