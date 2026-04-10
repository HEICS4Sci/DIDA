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

# ── kp 固定调优 ──
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_MAX_ACTIVE_LEVELS=1
export OMP_DYNAMIC=false
export OMP_SCHEDULE=static
export OMP_DISPLAY_AFFINITY=FALSE
export OMP_WAIT_POLICY=active
export OMPI_MCA_rmaps_base_display_map=0

export FENGWU_HBM_SIZE_GB=1.5
export FENGWU_MEM_SIZE_GB=6
export FENGWU_HBM_PAGE_SIZE=2m
# my_mempool 容量（单位 GiB；设为 0 表示禁用该池）
export DIDA_HBMPOOL_4K=2.2
export DIDA_HBMPOOL_2M=0.0
export DIDA_DDRPOOL_4K=1.0
export DIDA_DDRPOOL_2M=0.0
# 可选：4k | 2m（决定 EVD 优先使用哪个 HBM 池）
export DIDA_EVD_USE_HBM=4k
# 可选：error(0) | info(1) | debug(2)
export MY_MEMPOOL_LOG_LEVEL=error

ulimit -s unlimited
ulimit -c unlimited

DIR=$(pwd -P)

export ntasks_per_node_da="${ntasks_per_node_da:-16}"
export ntasks_per_node_ai="${ntasks_per_node_ai:-16}"

# ── rankfile（按作业 ID 命名，避免同目录多作业冲突）──
RFPATH="${CCS_JOB_ID:-unknown}-rankfile"
run_step "rankfile ${RFPATH}" ./kp-rankfile.sh "$CCS_ALLOC_FILE" "$RFPATH" \
  "$num_proc_da" "$ntasks_per_node_da" "$num_proc_ai" "$ntasks_per_node_ai" \
  "$num_nodes_da" "$num_nodes_ai"

# ── NUMA launcher ──
export NUMA_PER_NODE=16
export ENABLE_NUMA_DUPLICATION=1
export DIDA_EXE="${DIR}/dida.exe"
if [[ "$ENABLE_NUMA_DUPLICATION" == "1" ]]; then
  echo "[INFO] NUMA duplication enabled: ${DIDA_ROOT}/build/noshared_libraries/numa_*"
  export DIDA_EXE="${DIR}/kp-numa-launch.sh"
fi

if [[ "${ai_use_python:-false}" == "true" ]]; then
  echo "[ERROR] kp-drun.sh does not support ai_use_python=true" >&2
  exit 1
fi

export OMPI_MCA_rmaps_rank_file_physical=true
export OMPI_MCA_grpcomm_direct_priority=100
export OMPI_MCA_coll_tuned_use_dynamic_rules=true
export OMPI_MCA_coll_tuned_alltoallv_algorithm=1

export DIDA_TEST_MXN=0
export UCX_WARN_UNUSED_ENV_VARS=n
export UCX_TLS=sm,rc
export UCX_NET_DEVICES=roceroh0:1
export UCX_RC_VERBS_ROCE_LOCAL_SUBNET=y
export UCX_UD_VERBS_ROCE_LOCAL_SUBNET=y
export UCX_RNDV_THRESH=512K
export UCX_UD_VERBS_TX_QUEUE_LEN=1024
export UCX_UD_VERBS_RX_QUEUE_LEN=32768
export UCX_UD_VERBS_TIMEOUT=600s
export UCX_RC_TIMEOUT=600s
export UCX_RC_RETRY_COUNT=6
export BINDPROCNIC_NOSHOW=1
export LD_LIBRARY_PATH
export PATH

export CCS_DRUN_RANK_FILE=${DIR}/${RFPATH}
export CCS_JOB_RANK_FILE=${DIR}/${RFPATH}
TOTAL_PROCS=$(( num_proc_da + num_proc_ai ))
HELPER="${DIR}/kp-drun-helper.sh"
if [[ ! -x "${HELPER}" ]]; then
  HELPER="${DIDA_ROOT}/test/submit/kp-drun-helper.sh"
fi

CMD="drun -mpi pmix ${HELPER} ${DIR} ${DIDA_EXE}"

echo "=== Running Command ==="
echo "$CMD"
run_step eval $CMD
