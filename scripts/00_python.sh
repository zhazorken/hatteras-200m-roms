#!/bin/bash
# Gives the scripts their own Python in $WORK/pyenv. Expanse's system Python is too old, so this fetches a private one if needed.
set -e; H="$(cd "$(dirname "$0")/.." && pwd)"; source "$H/scripts/config.sh"; V="${PYENV:-$WORK/pyenv}"; mkdir -p "$WORK"; module purge 2>/dev/null || true
P=; for p in python3.13 python3.12 python3.11 python3.10 python3; do command -v $p >/dev/null && $p -c 'import sys,venv,ensurepip;sys.exit(sys.version_info<(3,10))' 2>/dev/null && { P=$p; break; }; done
if [ -z "$P" ]; then
 [ -x "$WORK/miniforge/bin/python" ] || { curl -sSfL -o "$WORK/miniforge.sh" https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh; bash "$WORK/miniforge.sh" -b -u -p "$WORK/miniforge"; rm "$WORK/miniforge.sh"; }
 P="$WORK/miniforge/bin/python"
fi
"$P" -m venv "$V"; "$V/bin/pip" install -q --upgrade pip; "$V/bin/pip" install -q numpy scipy netCDF4 xarray zarr fsspec aiohttp
"$V/bin/python" -c "import sys,numpy,scipy,netCDF4,xarray,zarr;print('Python ready:',sys.version.split()[0],'numpy',numpy.__version__,'netCDF4',netCDF4.__version__)"
