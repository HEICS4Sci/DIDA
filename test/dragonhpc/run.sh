#!/bin/bash
set -eo pipefail
umask 077
: "${CCS_JOB_ID:?Use Donau}" "${CCS_ALLOC_FILE:?}"
here=$(cd "$(dirname "$0")" && pwd -P)
root=$(cd "$here/../.." && pwd -P)
source "$HOME/DIDA-master/kp.sourceme"
source "$HOME/dragonhpc/0.15.0-py311/env.sh"
set -u
mode=$1
out="$(dirname "$root")/$mode-$CCS_JOB_ID"
mkdir "$out"
cd "$out"
trap 'rc=$?; echo "$rc" > exit-code; echo "DIDA_JOB_EXIT=$rc $(date -Is)"' EXIT
cp "$CCS_ALLOC_FILE" allocation
awk 'NF {print $1}' allocation | sort -u > nodes
mapfile -t hosts < nodes
[[ ${#hosts[@]} == 2 && ${hosts[0]} =~ ^cn[0-9]+$ && ${hosts[1]} =~ ^cn[0-9]+$ ]]
batch=$(hostname -s)
grep -Fxq "$batch" nodes
echo "job=$CCS_JOB_ID batch=$batch mode=$mode start=$(date -Is)"
cat allocation
mkdir ranklogs
reference="$HOME/DIDA-master/gtc-ls2-1228a/run-2786413/mpi"
base="$root/test/namelists/L1/L1-100km-cfengwu-C2-smoke-4c.input"
limit=500
case $mode in
    probe) limit=130 ;;
    *-ping)
        # The transport library can be tested before the forecast model finishes building.
        limit=130
        lib="$VIRTUAL_ENV/lib/python3.11/site-packages/dragon/lib"
        g++ -std=c++17 -O2 "$here/ping.cpp" "$root/COUPLER/src/dragon_transport.cpp" -I"$lib/../include" \
            -L"$lib" -Wl,-rpath,"$lib" -ldragon -pthread -o "$out/dragon_ping"
        ;;
    gtc) cp "$base" namelists.input ;;
    ddict|queue) cp "$here/dragon-4c.input" namelists.input ;;
    *) exit 2 ;;
esac
if [[ $mode != probe && $mode != *-ping ]]; then
    test -d "$reference/letkf_output_nc_to_bin"
    cmp "$base" "$reference/namelists.input"
    sha256sum "$root/build/dida.exe" namelists.input
    for i in {0..15}; do
        for j in 0 1; do
            echo "rank $((16*j+i))=${hosts[j]} slot=$((i*38))-$((i*38+19))" >> gtc.ranks
            echo "rank $i=${hosts[j]} slot=$((i*38))-$((i*38+19))" >> "${hosts[j]}.ranks"
        done
    done
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
export PBS_NODEFILE="$out/nodes" PBS_JOBID="$CCS_JOB_ID"
export DRAGON_ATTACH_DIR="/tmp/dida-dragon-$UID-$CCS_JOB_ID"
timeout -k 20s "$limit" python -B "$here/launch.py" "$mode" "$batch" "${hosts[@]}" 2>&1 | tee dragon.log
grep -q '^DIDA_DRAGON_OK' dragon.log
if [[ $mode == *-ping ]]; then
    for role in da nn; do grep -q 'DRAGON_PING_OK' "$role.mpi.log"; done
elif [[ $mode != probe ]]; then
    python -B "$here/verify.py" "$reference" "$out" --cycles 4
    python -B "$here/audit.py" "$out" "$mode"
fi
