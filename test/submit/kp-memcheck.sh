#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd -P)"
cd "$SCRIPT_DIR"
set -euo pipefail

ts() { date '+%Y-%m-%d %H:%M:%S.%N'; }
run_step() {
  local name="$1"; shift
  echo "=== ${name} begin $(ts) ==="
  "$@"
  echo "=== ${name} end   $(ts) ==="
}

echo "=== JOB_ID: ${CCS_JOB_ID:-unknown} ==="

export ntasks_per_node_da="${ntasks_per_node_da:-16}"
export ntasks_per_node_ai="${ntasks_per_node_ai:-16}"

# ── rankfile（按作业 ID 命名，避免同目录多作业冲突）──
RFPATH="${CCS_JOB_ID:-unknown}-rankfile"
run_step "rankfile ${RFPATH}" ./kp-rankfile.sh "$CCS_ALLOC_FILE" "$RFPATH" \
  "$num_proc_da" "$ntasks_per_node_da" "$num_proc_ai" "$ntasks_per_node_ai" \
  "$num_nodes_da" "$num_nodes_ai"

export OMPI_MCA_rmaps_rank_file_physical=true
export CCS_DRUN_RANK_FILE="${SCRIPT_DIR}/${RFPATH}"
export CCS_JOB_RANK_FILE="${SCRIPT_DIR}/${RFPATH}"

TOTAL_PROCS=$(( num_proc_da + num_proc_ai ))
HELPER="${SCRIPT_DIR}/kp-memcheck-helper.sh"
if [[ ! -x "${HELPER}" ]]; then
  HELPER="${DIDA_ROOT}/test/submit/kp-memcheck-helper.sh"
fi

CMD="drun -mpi pmix ${HELPER}"
echo "=== Running Command ==="
echo "$CMD"
run_step eval $CMD
