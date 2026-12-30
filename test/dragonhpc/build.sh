#!/bin/bash
# Run from a versioned DIDA source export inside a Donau allocation.
set -eo pipefail
umask 077
: "${CCS_JOB_ID:?Use dsub}"
source "$HOME/DIDA-master/kp.sourceme"
cd "$(dirname "$0")/../.."
root=$(pwd -P)
mode=${1:-native}
export DRAGON_ROOT="$HOME/dragonhpc/0.15.0-py311/venv/lib/python3.11/site-packages/dragon"
export LD_LIBRARY_PATH="$DRAGON_ROOT/lib:$LD_LIBRARY_PATH"
case "$mode" in
    native) opts="-DWITH_DRAGONHPC=OFF" ;;
    coupled) opts="-DWITH_DRAGONHPC=ON -DDRAGON_ROOT=$DRAGON_ROOT" ;;
    *) exit 2 ;;
esac
log="$root/build-$CCS_JOB_ID.log"
echo "$(date -Is) $mode $(hostname -s)"
incremental=0
if [[ -s build/CMakeCache.txt ]]; then
    incremental=1
    cmake -S . -B build $opts >"$log" 2>&1 || { tail -40 "$log"; exit 3; }
fi
# compile.sh can exit successfully even when make failed. Check the log and products.
DIDA_CMAKE_EXTRA="$opts" bash -e compile.sh kp >>"$log" 2>&1 || { tail -60 "$log"; exit 4; }
test -x build/dida.exe
# compile.sh only creates the per-NUMA copies for a fresh build.
if (( incremental )); then
    if [[ ! -x build/patchelf ]]; then ln -s "$root/test/scripts/patchelf" build/patchelf; fi
    (cd build && bash ../test/scripts/numa_duplication.sh ./dida.exe) >>"$log" 2>&1
fi
for i in {0..15}; do
    exe=build/noshared_libraries/numa_$i/dida.exe
    test -x "$exe"
    if [[ $mode == coupled ]]; then
        readelf -d "$exe" | grep -F 'libdragon.so' >/dev/null
    fi
done
ldd build/dida.exe > "$root/ldd-$CCS_JOB_ID.txt"
if grep -F 'not found' "$root/ldd-$CCS_JOB_ID.txt"; then exit 5; fi
if [[ $mode == coupled ]]; then
    nm build/dida.exe | grep -E ' T dida_dragon_open$'
    g++ -std=c++17 -O2 test/dragonhpc/ping.cpp "$(find build -name libdida_dragon_client.a -print -quit)" \
        -L"$DRAGON_ROOT/lib" -Wl,-rpath,"$DRAGON_ROOT/lib" -ldragon -pthread -o build/dragon_ping
fi
sha256sum build/dida.exe build/noshared_libraries/numa_*/dida.exe > "$mode.sha256"
echo "BUILD_OK $mode $(date -Is)"
