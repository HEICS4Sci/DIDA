#!/bin/bash
set -eo pipefail
cd "$1"
source ./fe-worker-env.sh
source ./dida_job.env
unset PYTHONPATH
if [[ $2 != mpi ]]; then exec bash ./fe-node-launch.sh; fi
source ./dida_env.sh
agent="/usr/bin/ssh -o BatchMode=yes -o StrictHostKeyChecking=yes -o UserKnownHostsFile=$PWD/../primary.keys"
args=(--mca plm rsh --mca plm_rsh_agent "$agent" --mca rmaps_rank_file_physical true
      -x PATH -x LD_LIBRARY_PATH -x UCX_TLS -x OMP_NUM_THREADS -x OMP_PROC_BIND -x OMP_PLACES)
wrapper=$PWD/dida_rank_wrapper.sh
nl=$PWD/namelists.input
exec mpirun --hostfile "$PWD/gtc.hosts" --rankfile "$PWD/gtc.ranks" \
  -n 16 "${args[@]}" "$wrapper" "$nl" : -n 16 "${args[@]}" "$wrapper" "$nl"
