#!/bin/bash
# DIDA MPI GTC vs FE alltoallv's independent 3-stage plan. Run from one fixed two-host Donau allocation.
set -eo pipefail
umask 077
source "$HOME/DIDA-master/kp.sourceme"
set -u
here=$(cd "$(dirname "$0")" && pwd -P)
src=$(cd "$here/../.." && pwd -P)
base=$HOME/DIDA-master/gtc-ls2-1228a/cpu-1228b
gtc=$base/DIDA/build/LIB/GTC/libgtc.a
python=$HOME/fusionengine-gate-venv/bin/python
(cd "$base" && sha256sum --quiet -c compiled.sha256)
echo "7536fbe499ff9cc61eb8fd92814b72d5d9860b798a755c7549068b6b233587da  $gtc" | sha256sum --quiet -c -
run=$src/slots-$CCS_JOB_ID
mkdir "$run"
cd "$run"
awk 'NF {print $1}' "$CCS_ALLOC_FILE" | sort -u > nodes
printf '%s\n' "$1" "$2" | cmp - nodes
cat nodes
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_PROC_BIND=false OMP_WAIT_POLICY=active
export UCX_TLS=sm,tcp,self UCX_RNDV_THRESH=512K UCX_NET_DEVICES=enp26s0f0
export GTC_GAP=1 GTC_DEVICE=enp26s0f0 GTC_SLOT_BENCH=1
fe=$src/FusionEngine
export PYTHONPATH="$fe/src:$fe"
export PYTHONDONTWRITEBYTECODE=1
sdk=$run/.runs/fe-sdk
release=$run/.runs/fe-release
hiredis=$HOME/fusionengine-gate-tools/redis-7.2.11/deps/hiredis
tool=$fe/src/fusionengine/dataexchange/redis/native/build.sh
bash -n "$fe/examples/dida_lingsheng/submit_lingsheng.sh"
(cd "$fe" && CC=mpicc "$python" -B setup.py build_ext --inplace >"$run/buffers.log")
CC=mpicc FC=mpifort AR=ar CFLAGS="-O2 -g" bash "$tool" --output-dir "$release" --hiredis-source "$hiredis"
CC=mpicc FC=mpifort AR=ar CFLAGS="-O2 -g -include $fe/benchmarks/dataexchange/gtc/dida_compare.h" \
    bash "$tool" --output-dir "$sdk" --hiredis-source "$hiredis"
mpicc -O2 -Wall -std=c99 -I"$release/include" "$fe/tests/assets/native/alltoallv_slot_probe.c" \
    "$release/lib/libfusionengine_data.a" -ldl -lpthread -lrt -o slot_probe
trials=(a-mpi a-8-sdk b-8-sdk b-mpi c-8-sdk c-mpi d-mpi d-8-sdk)
objs=("$gtc")
cxx=(mpicxx -O3 -Wall -std=c++14 -fopenmp -I"$sdk/include" -I"$src/LIB/GTC/include" -I"$src/LIB/GTC/src")
"${cxx[@]}" "$here/replay.cpp" "${objs[@]}" "$sdk/lib/libfusionengine_data.a" -ldl -lpthread -lrt -o replay
sha256sum slot_probe replay "${objs[@]}" "$sdk/lib/libfusionengine_data.a" "$here/replay.cpp" "$here/ls2_sweep.py" >hashes
opts=(-x PATH -x LD_LIBRARY_PATH -x PYTHONPATH -x GTC_GAP -x GTC_DEVICE -x GTC_SLOT_BENCH
      -x OMP_NUM_THREADS -x OMP_WAIT_POLICY -x OMP_PROC_BIND -x OPENBLAS_NUM_THREADS
      -x UCX_TLS -x UCX_RNDV_THRESH -x UCX_NET_DEVICES --mca btl_tcp_if_include enp26s0f0)
for i in {0..31}; do
    echo "rank $i=$(sed -n "$((i/16+1))p" nodes) slot=$((38*(i%16)))" >>ranks
done
for trial in "${trials[@]}"; do
    echo "$trial" >>order
    echo "$(date -Ins) BEGIN $trial"
    mode=sdk
    if [[ $trial == *-mpi ]]; then mode=mpi; fi
    dir=$trial/$mode
    mkdir -p "$dir/ranklogs"
    cp "$here/replay-rank.sh" "$dir/dida_rank_wrapper.sh"
    {
        printf 'export DIDA_DA_HOST=%q DIDA_NN_HOST=%q\n' "$1" "$2"
        echo 'export DIDA_FE_WAIT=45 GTC_SLOT_BENCH=1'
        if [[ $mode == sdk ]]; then
            echo 'export FUSIONENGINE_ALLTOALLV_SHM_SLOT=1 FE_COMPARE_DIDA_GTC=0'
        fi
    } >"$dir/dida_job.env"
    date +%s.%N >"$trial/begin"
    if [[ $mode == mpi ]]; then
        (
            cd "$dir"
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
    [[ $(grep -h '^\[checked\]' "$dir"/ranklogs/rank_*.log | wc -l) == 896 ]]
    echo "$(date -Ins) END $trial"
done
tar czf "../slots-$CCS_JOB_ID.tar.gz" nodes ranks hashes order "${trials[@]}"
echo SLOTS_OK
