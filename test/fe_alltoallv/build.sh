#!/bin/bash
# Build only in a scheduler allocation, with a separate DIDA build tree.
set -eo pipefail
: "${CCS_JOB_ID:?submit via dsub}"
root=$HOME/DIDA-master
fe=$HOME/FE-native-01
sdk=$fe/.runs/fe-sdk
source "$root/kp.sourceme"
cd "$fe"
"$HOME/fusionengine-gate-venv/bin/python" setup.py build_ext --inplace
ls src/fusionengine/dataexchange/shared_memory/_buffers*.so
test -f "$sdk/lib/libfusionengine_fortran.a"
cd "$root/build-fe-native01"
DIDA_CMAKE_EXTRA="-DWITH_FE_SDK=ON -DDIDA_FE_AUDIT=ON -DFE_SDK_ROOT=$sdk" bash compile.sh kp
test -x build/noshared_libraries/numa_15/dida.exe
nm build/dida.exe | grep ' T fs_data_alltoallv_f32$'
sha256sum build/dida.exe
echo BUILD_OK
