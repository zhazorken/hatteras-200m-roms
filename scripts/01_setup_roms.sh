#!/bin/bash
# Gets UCLA-ROMS at the tested version and builds partit and ncjoin.
set -e; source "$(dirname "$0")/env.sh"; V=053513016e14d7dbae03ec73477c4e728fa778f7
[ -d "$ROMS_ROOT/.git" ] || git clone https://github.com/CESR-lab/ucla-roms.git "$ROMS_ROOT"
cd "$ROMS_ROOT"; [ "$(git rev-parse HEAD)" = "$V" ] || git checkout -q "$V"
cp -r ci/ci_makefiles/src/. src/; cp -r ci/ci_makefiles/Work/. Work/; cp -r ci/ci_makefiles/Tools-Roms/. Tools-Roms/
# As shipped, partit makes no files for 1,000 or more processors: it mistakes a 4-digit piece number for a time stamp.
sed -i 's/parameter :: digits=4/parameter :: digits=6/' Tools-Roms/insert_node.F
# AMD EPYC vector instructions, as SDSC advises for the Intel compiler
[ "$CLUSTER" = expanse ] && ! grep -q march=core-avx2 src/Makedefs.inc && sed -i 's/FFLAGS = -O3 -ip /FFLAGS = -O3 -ip -march=core-avx2 /' src/Makedefs.inc
cd Tools-Roms; rm -f *.f *.o partit ncjoin; make mpc partit ncjoin; ls -la partit ncjoin; echo "ROMS ready in $ROMS_ROOT"
