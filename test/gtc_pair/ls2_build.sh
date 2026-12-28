#!/bin/bash
set -eo pipefail
umask 077
: "${CCS_JOB_ID:?Donau required}"
base=$(cd "$(dirname "$0")/../../.." && pwd -P)
source "$HOME/DIDA-master/kp.sourceme"
export FE_HOME=$base/FusionEngine FE_PYTHON=$HOME/fusionengine-gate-venv/bin/python
export DIDA_ROOT=$base/DIDA FE_SDK_ROOT=$FE_HOME/.runs/fe-sdk
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1
cd "$HOME"
sha256sum --quiet -c deploy-1228/inputs.sha256
cd "$FE_HOME"
export PYTHONPATH=$FE_HOME/src:$FE_HOME
"$FE_PYTHON" setup.py build_ext --inplace >"$base/extension.log" 2>&1 || { tail -32 "$base/extension.log"; exit 2; }
CC=mpicc FC=mpifort AR=ar CFLAGS="-O2 -g -include $FE_HOME/benchmarks/dataexchange/gtc/dida_compare.h" \
  bash src/fusionengine/dataexchange/redis/native/build.sh --output-dir "$FE_SDK_ROOT" \
  --hiredis-source "$HOME/fusionengine-gate-tools/redis-7.2.11/deps/hiredis"
"$FE_PYTHON" -c 'import fusionengine; from fusionengine.dataexchange.shared_memory.buffers import require_native_module; print(fusionengine.__file__,require_native_module().__file__)'
cd "$DIDA_ROOT"
DIDA_CMAKE_EXTRA="-DWITH_FE_SDK=ON -DDIDA_GTC_TRACE=ON -DDIDA_FE_AUDIT=OFF -DFE_SDK_ROOT=$FE_SDK_ROOT" \
  bash compile.sh kp >"$base/compile.log" 2>&1 || { tail -40 "$base/compile.log"; exit 3; }
for i in {0..15}; do test -x "build/noshared_libraries/numa_$i/dida.exe"; done
ldd build/dida.exe >"$base/ldd"
if grep -E 'not found|nsls_zhangmy' "$base/ldd"; then exit 4; fi
nm build/dida.exe | grep -E ' T (fs_data_alltoallv_f32|fs_gtc_trace_emit)$'
strings build/dida.exe | grep -F '[gtc-clock]'
cd "$base"
sha256sum DIDA/build/dida.exe FusionEngine/.runs/fe-sdk/lib/*.a FusionEngine/src/fusionengine/dataexchange/shared_memory/_buffers*.so > compiled.sha256
cat compiled.sha256
echo BUILD_OK
