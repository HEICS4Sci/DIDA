#!/bin/bash
# Run in a fresh build tree with a matching FE source export. No production changes.
set -eo pipefail
: "${CCS_JOB_ID:?dsub required}"
source "$HOME/DIDA-master/kp.sourceme"
root=$(cd "$(dirname "$0")/../.." && pwd -P)
fe=$HOME/FE-gtc-clock01
sdk=$fe/.runs/fe-sdk
cd "$fe"
"$HOME/fusionengine-gate-venv/bin/python" setup.py build_ext --inplace
CC=mpicc FC=mpifort AR=ar CFLAGS="-O2 -g -include $fe/benchmarks/dataexchange/gtc/dida_compare.h" \
  bash src/fusionengine/dataexchange/redis/native/build.sh --output-dir "$sdk" \
  --hiredis-source "$HOME/gtc3-exp/hiredis"
cd "$root"
DIDA_CMAKE_EXTRA="-DWITH_FE_SDK=ON -DDIDA_GTC_TRACE=ON -DDIDA_FE_AUDIT=OFF -DFE_SDK_ROOT=$sdk" bash compile.sh kp
test -x build/noshared_libraries/numa_15/dida.exe
nm build/dida.exe | grep ' T fs_data_alltoallv_f32$'
strings build/dida.exe | grep -F 'FE_COMPARE_DIDA_GTC'
sha256sum build/dida.exe "$sdk"/lib/*.a
nm build/dida.exe | grep ' T fs_gtc_trace_emit$'
strings build/dida.exe | grep -F '[gtc-clock]'
echo GTC_PAIR_BUILD_OK
