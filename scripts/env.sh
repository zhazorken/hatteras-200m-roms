# Modules and paths. Module names follow the UCLA-ROMS examples for Expanse; check them with "module spider netcdf-fortran".
HATTERAS_REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; export HATTERAS_REPO
[ -f "$HATTERAS_REPO/scripts/config.sh" ] || { echo "copy scripts/config.example.sh to scripts/config.sh and edit it"; return 1 2>/dev/null || exit 1; }
unset ROMS_ROOT     # a login file may point it at another copy of ROMS. To use one on purpose, set ROMS_ROOT in config.sh
source "$HATTERAS_REPO/scripts/config.sh"
export ROMS_ROOT="${ROMS_ROOT:-$WORK/ucla-roms}"
case $CLUSTER in
 expanse)
  module purge; module load slurm cpu/0.15.4 intel/19.1.1.217 mvapich2/2.3.4 netcdf-c/4.7.4 netcdf-fortran/4.5.3
  export MV2_USE_RDMA_CM=0 MV2_IBA_HCA=mlx5_2 COMPILER=ifort NETCDFHOME=$NETCDF_FORTRANHOME MPIHOME=$MVAPICH2HOME MPIRUN="srun --mpi=pmi2" ;;
 sycamore|longleaf)
  # edit after "module avail": a compiler, an MPI built with it, and netcdf-fortran built with it
  export COMPILER=${COMPILER:-gnu} MPIRUN=${MPIRUN:-mpirun} ;;
esac
export PATH="$ROMS_ROOT/Tools-Roms:$PATH"
# "module purge" drops any Python module, so the Python packages live in their own environment (docs/RUNBOOK.md)
[ -d "${PYENV:-$WORK/pyenv}/bin" ] && export PATH="${PYENV:-$WORK/pyenv}/bin:$PATH"
ulimit -n "$(ulimit -Hn)" 2>/dev/null || true     # partit keeps one file open per processor
