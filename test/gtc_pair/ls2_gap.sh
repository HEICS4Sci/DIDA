#!/bin/bash
# Keep both launch methods on one allocation. Time only the 34 remote edges.
set -eo pipefail
umask 077
source "$HOME/DIDA-master/kp.sourceme"
set -u
here=$(cd "$(dirname "$0")" && pwd -P)
base=$(cd "$here/../../.." && pwd -P)
sdk=$base/FusionEngine/.runs/fe-sdk
python=$HOME/fusionengine-gate-venv/bin/python
cd "$base"
sha256sum --quiet -c compiled.sha256
mkdir "gap-$CCS_JOB_ID"
cd "gap-$CCS_JOB_ID"
run=$PWD
awk 'NF {print $1}' "$CCS_ALLOC_FILE" | sort -u >nodes
cmp nodes "$base/run-2786796/nodes"
if [[ ${1:-wire} == devices ]]; then
    src=replay.cpp
    inputs=(-I"$base/DIDA/LIB/GTC/include" "$base/DIDA/build/LIB/GTC/libgtc.a")
    trials=(a-mpi-auto a-8-enp26s0f0 a-mpi-enp26s0f0 a-mpi-roh1 a-8-roh1
            b-8-roh1 b-mpi-roh1 b-mpi-enp26s0f0 b-8-enp26s0f0 b-mpi-auto)
else
    src=wire.cpp
    inputs=()
    trials=(a-8-compact a-mpi a-8-spread b-8-spread b-mpi b-8-compact)
fi
mpicxx -O3 -Wall -std=c++14 -I"$sdk/include" "$here/$src" "${inputs[@]}" \
  "$sdk/lib/libfusionengine_data.a" -ldl -lpthread -lrt -fopenmp -o replay
sha256sum replay "$sdk/lib/libfusionengine_data.a" "$here/$src" "$here/ls2_sweep.py" >hashes
if [[ $src == replay.cpp ]]; then sha256sum "${inputs[1]}" >>hashes; fi
export PYTHONPATH="$base/FusionEngine/src:$base/FusionEngine"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_PROC_BIND=false
export UCX_TLS=sm,tcp,self UCX_RNDV_THRESH=512K GTC_GAP=1
unset GTC_SPREAD
opts=(-x PATH -x LD_LIBRARY_PATH -x PYTHONPATH -x GTC_GAP
      -x OMP_NUM_THREADS -x OMP_PROC_BIND -x OPENBLAS_NUM_THREADS -x UCX_TLS -x UCX_RNDV_THRESH)
for i in {0..31}; do
    echo "rank $i=$(sed -n "$((i/16+1))p" nodes) slot=$((38*(i%16)))" >>ranks
done
for trial in "${trials[@]}"; do
    echo "$trial" >>order
    echo "$(date -Ins) BEGIN $trial"
    mode=bridge
    if [[ $trial == *-mpi* ]]; then mode=mpi; fi
    net=()
    if [[ $src == replay.cpp && $trial != *-auto ]]; then
        device=${trial##*-}
        if [[ $mode == mpi ]]; then
            net=(-x "UCX_NET_DEVICES=$device" --mca btl_tcp_if_include "$device")
        else
            net=(-x "GTC_DEVICE=$device")
        fi
    fi
    mkdir -p "$trial/$mode/ranklogs"
    cp "$here/replay-rank.sh" "$trial/$mode/dida_rank_wrapper.sh"
    printf 'export DIDA_DA_HOST=%q DIDA_NN_HOST=%q\n' "$(head -1 nodes)" "$(tail -1 nodes)" >"$trial/$mode/dida_job.env"
    date +%s.%N >"$trial/begin"
    if [[ $mode == mpi ]]; then
        (
            cd "$trial/mpi"
            mpirun --rankfile "$run/ranks" --mca rmaps_rank_file_physical true \
                "${opts[@]}" "${net[@]}" -np 32 bash "$PWD/dida_rank_wrapper.sh" mpi
            echo 0 >../rc
        )
    else
        echo "$trial" >current
        mpirun --bind-to none --map-by ppr:1:node -np 2 "${opts[@]}" "${net[@]}" \
            "$python" -B "$here/ls2_sweep.py" "$run" current
    fi
    date +%s.%N >"$trial/end"
    if [[ $src == replay.cpp ]]; then
        [[ $(grep -h '^\[checked\]' "$trial/$mode"/ranklogs/rank_*.log | wc -l) == 320 ]]
    else
        [[ $(grep -h '^\[wire-ok\]' "$trial/$mode"/ranklogs/rank_*.log | wc -l) == 32 ]]
    fi
    echo "$(date -Ins) END $trial"
done
tar czf "../gap-$CCS_JOB_ID.tar.gz" nodes ranks hashes order a-* b-*
echo GAP_OK
