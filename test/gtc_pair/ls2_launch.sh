#!/bin/bash
set -eo pipefail
cd "$1"
if [[ $2 != mpi ]]; then
  # Each node already owns one launch replica. The two inner MPI worlds are
  # independent of the outer two-process HMPI bootstrap.
  for name in ${!OMPI_@} ${!PMIX_@} ${!PMI_@} ${!OPAL_@}; do unset "$name"; done
  unset PYTHONPATH
  source ./fe-worker-env.sh
  export CCS_JOB_ID=$3 CCS_ALLOC_FILE="$PWD/../allocation" FUSIONENGINE_LAUNCH_REPLICA=1
  export FUSIONENGINE_NODE_LOG_ROOT="$PWD/fe-nodelogs"
  session="$PWD/fe-session-$CCS_JOB_ID"
  echo "replica $(hostname -s) $(grep Cpus_allowed_list /proc/self/status)"
  if [[ $2 == bridge-* || $2 == *-dedicated || $2 == *-shared ]]; then
    here=$(cd "$(dirname "$0")" && pwd -P)
    timeout 1200 "$FE_PYTHON" -B "$here/ls2_owner.py" "$PWD/.." "$2" \
      </dev/null >"owner-$(hostname -s).log" 2>&1 &
  fi
  cd "$FE_HOME"
  exec "$FE_PYTHON" -m fusionengine.launch --platform dsub --session-dir "$session" \
    --startup-timeout "$FE_SESSION_TIMEOUT" -- $FE_APP_ARGS
fi
source ./dida_job.env
source ./dida_env.sh
args=(--mca rmaps_rank_file_physical true
      -x PATH -x LD_LIBRARY_PATH -x UCX_TLS -x OMP_NUM_THREADS -x OMP_PROC_BIND -x OMP_PLACES)
wrapper=$PWD/dida_rank_wrapper.sh
nl=$PWD/namelists.input
exec mpirun --rankfile "$PWD/gtc.ranks" \
  -n 16 "${args[@]}" "$wrapper" "$nl" : -n 16 "${args[@]}" "$wrapper" "$nl"
