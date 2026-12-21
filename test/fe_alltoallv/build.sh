#!/bin/bash
# Build only in a scheduler allocation, with a separate DIDA build tree.
set -eo pipefail
: "${CCS_JOB_ID:?submit via dsub}"
root=$HOME/DIDA-master
fe=$HOME/FusionEngine-a2av-ffa934d/runtime
sdk=$HOME/gtc3-exp/.runs/fe-sdk
source "$root/kp.sourceme"
cd "$fe"
"$HOME/fusionengine-gate-venv/bin/python" setup.py build_ext --inplace
ls src/fusionengine/dataexchange/shared_memory/_buffers*.so
cd "$root/build-fe-a2av-ffa934d"
DIDA_CMAKE_EXTRA="-DWITH_FE_SDK=ON -DFE_SDK_ROOT=$sdk" bash compile.sh kp
test -x build/noshared_libraries/numa_15/dida.exe
nm build/dida.exe | grep ' T dida_fe_alltoallv$'
sha256sum build/dida.exe
echo BUILD_OK
