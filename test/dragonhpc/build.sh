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
    native) opts="-DWITH_DRAGONHPC=OFF -DWITH_FE_SDK=OFF" ;;
    coupled) opts="-DWITH_DRAGONHPC=ON -DDRAGON_ROOT=$DRAGON_ROOT -DWITH_FE_SDK=OFF" ;;
    paired)
        export FE_SDK_ROOT="$HOME/DIDA-master/pr6-numa-1229a/.runs/fe-sdk"
        test -s "$FE_SDK_ROOT/lib/libfusionengine_fortran.a"
        opts="-DWITH_DRAGONHPC=ON -DDRAGON_ROOT=$DRAGON_ROOT -DWITH_FE_SDK=ON -DFE_SDK_ROOT=$FE_SDK_ROOT"
        ;;
    *) exit 2 ;;
esac
log="$root/build-$CCS_JOB_ID.log"
echo "$(date -Is) $mode $(hostname -s)"
if [[ -s build/CMakeCache.txt ]]; then
    cmake -S . -B build $opts >"$log" 2>&1 || { tail -40 "$log"; exit 3; }
fi
# compile.sh can exit successfully even when make failed. Check the log and products.
DIDA_CMAKE_EXTRA="$opts" bash -e compile.sh kp >>"$log" 2>&1 || { tail -60 "$log"; exit 4; }
test -x build/dida.exe
# compile.sh refreshes the copies after both fresh and incremental builds.
for i in {0..15}; do
    exe=build/noshared_libraries/numa_$i/dida.exe
    [[ -x $exe && ! $exe -ot build/dida.exe ]]
    if [[ $mode != native ]]; then
        readelf -d "$exe" | grep -F 'libdragon.so' >/dev/null
    fi
done
ldd build/dida.exe > "$root/ldd-$CCS_JOB_ID.txt"
if grep -F 'not found' "$root/ldd-$CCS_JOB_ID.txt"; then exit 5; fi
if [[ $mode != native ]]; then
    nm build/dida.exe | grep -E ' T dida_dragon_open$'
fi
if [[ $mode == paired ]]; then
    nm build/dida.exe | grep -E ' T fs_data_(put|get)_f32$'
fi
sha256sum build/dida.exe build/noshared_libraries/numa_*/dida.exe > "$mode.sha256"
echo "BUILD_OK $mode $(date -Is)"
