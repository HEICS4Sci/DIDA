#!/bin/bash
set -euo pipefail
source ./dida_job.env
rank=${OMPI_COMM_WORLD_RANK:-${HMPI_COMM_WORLD_RANK:?}}
role=$1
if [[ $role == mpi ]]; then
  role=da
  if (( rank>=16 )); then role=nn; fi
  rank=$((rank%16))
fi
host=$DIDA_DA_HOST
if [[ $role == nn ]]; then host=$DIDA_NN_HOST; fi
[[ $(hostname -s) == "$host" ]]
exec ../../replay "$role" "${PWD##*/}" >"ranklogs/rank_${role}_$rank.log" 2>&1
