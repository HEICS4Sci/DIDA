#!/bin/bash
# Replay the same DIDA communication graph with 1 vs. 8 SHM service CPUs.
set -eo pipefail
umask 077
source "$HOME/DIDA-master/kp.sourceme"
set -u
here=$(cd "$(dirname "$0")" && pwd -P)
base=$(cd "$here/../../.." && pwd -P)
root=$base/DIDA
sdk=$base/FusionEngine/.runs/fe-sdk
python=$HOME/fusionengine-gate-venv/bin/python
cd "$base"
sha256sum --quiet -c compiled.sha256
mkdir "sweep-$CCS_JOB_ID"
cd "sweep-$CCS_JOB_ID"
awk 'NF {print $1}' "$CCS_ALLOC_FILE" | sort -u >nodes
cmp nodes "$base/run-2786413/nodes"
mpicxx -O3 -Wall -std=c++14 -fopenmp -I"$root/LIB/GTC/include" -I"$sdk/include" \
  "$here/replay.cpp" "$root/build/LIB/GTC/libgtc.a" "$sdk/lib/libfusionengine_data.a" \
  -ldl -lpthread -lrt -o replay
sha256sum replay "$root/build/LIB/GTC/libgtc.a" "$sdk/lib/libfusionengine_data.a" >hashes
export PYTHONPATH="$base/FusionEngine/src:$base/FusionEngine"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_PROC_BIND=false
export UCX_TLS=sm,tcp,self UCX_RNDV_THRESH=512K
for trial in r1-1 r1-8 r2-8 r2-1 r3-1 r3-8 r4-8 r4-1; do
  echo "$trial" >>order
  mkdir -p "$trial/bridge/ranklogs"
  cp "$here/replay-rank.sh" "$trial/bridge/dida_rank_wrapper.sh"
  printf 'export DIDA_DA_HOST=%q DIDA_NN_HOST=%q\n' "$(head -1 nodes)" "$(tail -1 nodes)" >"$trial/bridge/dida_job.env"
done
mpirun --bind-to none --map-by ppr:1:node -np 2 -x PATH -x LD_LIBRARY_PATH -x PYTHONPATH \
  -x OMP_NUM_THREADS -x OMP_PROC_BIND -x OPENBLAS_NUM_THREADS -x UCX_TLS -x UCX_RNDV_THRESH \
  "$python" -B "$here/ls2_sweep.py" "$PWD"
[[ $(grep -h '^\[checked\]' r*/bridge/ranklogs/rank_*.log | wc -l) == 1024 ]]
echo SWEEP_OK
