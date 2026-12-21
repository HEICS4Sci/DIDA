#!/bin/bash
set -euo pipefail
export FUSIONENGINE_TASK_RANK=${OMPI_COMM_WORLD_RANK:-${HMPI_COMM_WORLD_RANK:?}}
lo=$((38*FUSIONENGINE_TASK_RANK))
hi=$((lo+OMP_NUM_THREADS-1))
exec taskset -c "$lo-$hi" bash "$PWD/dida_rank_wrapper.sh" "$1" "$PWD/namelists.input"
