#!/bin/bash
# 16+16 DIDA native GTC plan. Run from one fixed two-host Donau allocation.
set -eo pipefail
umask 077
source "$HOME/DIDA-master/kp.sourceme"
set -u
here=$(cd "$(dirname "$0")" && pwd -P)
src=$(cd "$here/../.." && pwd -P)
base=$HOME/DIDA-master/gtc-ls2-1228a/cpu-1228b
sdk=$base/FusionEngine/.runs/fe-sdk
gtc=$base/DIDA/build/LIB/GTC/libgtc.a
python=$HOME/fusionengine-gate-venv/bin/python
(cd "$base" && sha256sum --quiet -c compiled.sha256)
echo "7536fbe499ff9cc61eb8fd92814b72d5d9860b798a755c7549068b6b233587da  $gtc" | sha256sum --quiet -c -
run=$src/slots-$CCS_JOB_ID
mkdir "$run"
cd "$run"
awk 'NF {print $1}' "$CCS_ALLOC_FILE" | sort -u > nodes
if [[ ${1:-} != mock ]]; then
    printf '%s\n' "$1" "$2" | cmp - nodes
fi
cat nodes
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_PROC_BIND=false OMP_WAIT_POLICY=active
export UCX_TLS=sm,tcp,self UCX_RNDV_THRESH=512K UCX_NET_DEVICES=enp26s0f0
export GTC_GAP=1 GTC_DEVICE=enp26s0f0 GTC_SLOT_BENCH=1
export PYTHONPATH="$base/FusionEngine/src:$base/FusionEngine"
trials=(a-mpi a-8-event a-8-1 a-8-2 a-8-4 b-8-4 b-8-2 b-8-1 b-8-event b-mpi)
if [[ ${3:-} == shm ]]; then
    fe=$src/FusionEngine
    sdk=$run/.runs/fe-sdk
    CC=mpicc FC=mpifort AR=ar CFLAGS="-O2 -g -include $fe/benchmarks/dataexchange/gtc/dida_compare.h" \
        bash "$fe/src/fusionengine/dataexchange/redis/native/build.sh" --output-dir "$sdk" \
        --hiredis-source "$HOME/fusionengine-gate-tools/redis-7.2.11/deps/hiredis"
    mpicc -O2 -Wall -std=c99 -I"$sdk/include" "$fe/tests/assets/native/shm_slot_probe.c" \
        "$sdk/lib/libfusionengine_data.a" -ldl -lpthread -lrt -o slot_probe
    # Reverse each block and alternate the position of the MPI reference.
    trials=(a-mpi a-8-1 a-8-shm b-8-shm b-8-1 b-mpi
            c-8-1 c-8-shm c-mpi d-mpi d-8-shm d-8-1)
fi
cxx=(mpicxx -O3 -Wall -std=c++14 -fopenmp -I"$sdk/include" -I"$src/LIB/GTC/include" -I"$src/LIB/GTC/src")
# Only these two translation units include the private transport handle.
for unit in trans_fe trans_fe_run; do
    "${cxx[@]}" -g -fPIC -DWITH_FE_SDK -DDIDA_KP -DDIDA_GTC_TRACE -c \
        "$src/LIB/GTC/src/$unit.cpp" -o "$unit.o"
done
objs=(trans_fe.o trans_fe_run.o "$gtc")
"${cxx[@]}" "$src/LIB/GTC/tests/fe_mock_test.cpp" "${objs[@]}" -ldl -lpthread -lrt -o mock
timeout 75 ./mock >mock.out 2>mock.err || { tail -30 mock.out; tail -12 mock.err; exit 2; }
tail -1 mock.out
if [[ $1 == mock ]]; then exit 0; fi
"${cxx[@]}" "$here/replay.cpp" "${objs[@]}" "$sdk/lib/libfusionengine_data.a" -ldl -lpthread -lrt -o replay
sha256sum mock replay "${objs[@]}" "$sdk/lib/libfusionengine_data.a" "$here/replay.cpp" "$here/ls2_sweep.py" >hashes
opts=(-x PATH -x LD_LIBRARY_PATH -x PYTHONPATH -x GTC_GAP -x GTC_DEVICE -x GTC_SLOT_BENCH
      -x OMP_NUM_THREADS -x OMP_WAIT_POLICY -x OMP_PROC_BIND -x OPENBLAS_NUM_THREADS
      -x UCX_TLS -x UCX_RNDV_THRESH -x UCX_NET_DEVICES --mca btl_tcp_if_include enp26s0f0)
for i in {0..31}; do
    echo "rank $i=$(sed -n "$((i/16+1))p" nodes) slot=$((38*(i%16)))" >>ranks
done
for trial in "${trials[@]}"; do
    echo "$trial" >>order
    echo "$(date -Ins) BEGIN $trial"
    mode=bridge
    if [[ $trial == *-mpi ]]; then mode=mpi; fi
    dir=$trial/$mode
    mkdir -p "$dir/ranklogs"
    cp "$here/replay-rank.sh" "$dir/dida_rank_wrapper.sh"
    {
        printf 'export DIDA_DA_HOST=%q DIDA_NN_HOST=%q\n' "$1" "$2"
        echo 'export DIDA_FE_WAIT=45 GTC_SLOT_BENCH=1'
        if [[ $trial == *-8-[124] ]]; then
            echo "export DIDA_FE_GTC3_SYNC=slots DIDA_FE_GTC3_SLOTS=${trial##*-}"
        elif [[ $trial == *-8-shm ]]; then
            echo "export DIDA_FE_GTC3_SYNC=shm DIDA_FE_GTC3_SLOTS=1"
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
tar czf "../slots-$CCS_JOB_ID.tar.gz" nodes ranks hashes order mock.out "${trials[@]}"
echo SLOTS_OK
