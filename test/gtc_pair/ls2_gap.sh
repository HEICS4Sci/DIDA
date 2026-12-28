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
mpicxx -O3 -Wall -std=c++14 -I"$sdk/include" "$here/wire.cpp" \
  "$sdk/lib/libfusionengine_data.a" -ldl -lpthread -lrt -fopenmp -o replay
sha256sum replay "$sdk/lib/libfusionengine_data.a" "$here/wire.cpp" "$here/ls2_sweep.py" >hashes
export PYTHONPATH="$base/FusionEngine/src:$base/FusionEngine"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_PROC_BIND=false
export UCX_TLS=sm,tcp,self UCX_RNDV_THRESH=512K GTC_GAP=1
unset GTC_SPREAD
opts=(-x PATH -x LD_LIBRARY_PATH -x PYTHONPATH -x GTC_GAP
      -x OMP_NUM_THREADS -x OMP_PROC_BIND -x OPENBLAS_NUM_THREADS -x UCX_TLS -x UCX_RNDV_THRESH)
for i in {0..31}; do
    echo "rank $i=$(sed -n "$((i/16+1))p" nodes) slot=$((38*(i%16)))" >>ranks
done
for trial in a-8-compact a-mpi a-8-spread b-8-spread b-mpi b-8-compact; do
    echo "$trial" >>order
    echo "$(date -Ins) BEGIN $trial"
    mode=bridge
    if [[ $trial == *-mpi ]]; then mode=mpi; fi
    mkdir -p "$trial/$mode/ranklogs"
    cp "$here/replay-rank.sh" "$trial/$mode/dida_rank_wrapper.sh"
    printf 'export DIDA_DA_HOST=%q DIDA_NN_HOST=%q\n' "$(head -1 nodes)" "$(tail -1 nodes)" >"$trial/$mode/dida_job.env"
    date +%s.%N >"$trial/begin"
    if [[ $mode == mpi ]]; then
        (
            cd "$trial/mpi"
            mpirun --rankfile "$run/ranks" --mca rmaps_rank_file_physical true \
                "${opts[@]}" -np 32 bash "$PWD/dida_rank_wrapper.sh" mpi
            echo 0 >../rc
        )
    else
        echo "$trial" >current
        mpirun --bind-to none --map-by ppr:1:node -np 2 "${opts[@]}" \
            "$python" -B "$here/ls2_sweep.py" "$run" current
    fi
    date +%s.%N >"$trial/end"
    [[ $(grep -h '^\[wire-ok\]' "$trial/$mode"/ranklogs/rank_*.log | wc -l) == 32 ]]
    echo "$(date -Ins) END $trial"
done
tar czf "../gap-$CCS_JOB_ID.tar.gz" nodes ranks hashes order a-* b-*
echo GAP_OK
