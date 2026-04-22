#!/bin/bash
# AI wrapper: $1 = JOB_RUNDIR, $2.. = 实际命令
export KML_BLAS_USE_HBM=0
JOB_RUNDIR="$1"; shift
HOST_TAG="${HOSTNAME:-$(hostname)}"
JOB_TAG="${CCS_JOB_ID:-unknown}"
MARKER_PREFIX="/tmp/.kp_sync_${HOST_TAG}_${JOB_TAG}_ai"
STEP1_MARKER="${MARKER_PREFIX}_prep_done"
_ntai="${ntasks_per_node_ai:-16}"
_npd="${num_proc_da:-0}"
NUMA_STEP=$(( ${NUMA_PER_NODE:-16} / _ntai ))
export RANK_NUMA=$(( (OMPI_COMM_WORLD_RANK - _npd) % _ntai * NUMA_STEP ))

cleanup_on_exit() {
  local ec=$?
  rm -f "$STEP1_MARKER"
  if [[ "${RANK_NUMA:-}" == "0" ]]; then
    (cd /home/share/zhouyongxiao/share/performance_tune && ./root_proxy hugepage.sh 0 0 0 0 0 0 0 0 quiet) || true
  fi
  exit "$ec"
}
trap cleanup_on_exit EXIT

ts() { date '+%Y-%m-%d %H:%M:%S.%N'; }
run_timed_step() {
  local name="$1"; shift
  local t0 t1
  # t0=$(date +%s)
  # echo "=== [${HOST_TAG}] ${name} begin $(ts) ==="
  "$@"
  # t1=$(date +%s)
  # echo "=== [${HOST_TAG}] ${name} end   $(ts), elapsed=$((t1 - t0))s ==="
}

# cd "$JOB_RUNDIR" || { echo "[kp-ai] cd failed" >&2; exit 1; }
# if [[ "$RANK_NUMA" == "0" ]]; then
#   rm -f "$STEP1_MARKER"
#   cd /work_ssd/software/performance_tune
#   # run_timed_step "AI set_cpu_frequency" ./root_proxy set_cpu_frequency.sh 0-607 1.55GHz quite
#   # run_timed_step "AI drop_cache" ./root_proxy drop_cache.sh
#   # run_timed_step "AI refresh_mem_used" ./root_proxy refresh_mem_used.sh
#   # run_timed_step "AI hugepage set" ./root_proxy hugepage.sh 0 0 0 0 0 2048 0 0 quiet
#   # run_timed_step "AI hugepage set" ./root_proxy hugepage.sh 0 0 0 0 0 0 0 0 quiet
#   run_timed_step "AI reset" ./root_proxy node_reset.sh
#   : > "$STEP1_MARKER"
# else
#   while [[ ! -f "$STEP1_MARKER" ]]; do sleep 0.1; done
# fi

cd "$JOB_RUNDIR" || exit 1

if [[ "${RANK_NUMA:-}" == "0" ]]; then
  echo "=== [${HOST_TAG}] DIDA-START $(ts) ==="
fi

"$@"
# exit $?
