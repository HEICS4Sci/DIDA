#!/bin/bash
#DSUB --mpi hmpi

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
export DIDA_FUXI_PREC=bf16 # fp32,bf16
# export DIDA_EVD_BACKEND=chevd # syevd,pbj,chevd
# export DIDA_EVD_BACKEND=pbj
# export DIDA_EVD_BACKEND=chevd
export DIDA_EVD_BACKEND=chevd
export CHEVD_TOL=10
export DIDA_EVD_BACKEND="$(printf '%s' "${DIDA_EVD_BACKEND}" | tr '[:upper:]' '[:lower:]')"

export GTC_MSTAGE_DIDA_98=3stage+fastsetup+ondemandbuffer+color:10000+window:8
# export GTC_MSTAGE_DIDA_98=3stage_locality+fastsetup+ondemandbuffer+color:10000+window:8
# export GTC_MSTAGE_DIDA_98=3stage_rack+fastsetup+ondemandbuffer+color:10000+window:8+rackgrp:32

export GTC_MSTAGE_DIDA_99=3stage+fastsetup+ondemandbuffer+color:10000+window:8
# export GTC_MSTAGE_DIDA_99=3stage_locality+fastsetup+ondemandbuffer+color:10000+window:8
# export GTC_MSTAGE_DIDA_99=3stage_rack+fastsetup+ondemandbuffer+color:10000+window:8+rackgrp:32

export UCX_TLS=rc

case "${DIDA_EVD_BACKEND}" in
  syevd|pbj|chevd)
    ;;
  *)
    echo "[WARN] Invalid DIDA_EVD_BACKEND=${DIDA_EVD_BACKEND}, fallback to syevd"
    export DIDA_EVD_BACKEND=syevd
    ;;
esac

PBJ_EXPORT_ARGS=""
unset PBJ_CANDIDATE PBJ_QRT PBJ_IMPLICIT_Q PBJ_BS PBJ_MAX_ITER PBJ_ERR
if [[ "${DIDA_EVD_BACKEND}" == "pbj" ]]; then
  export PBJ_CANDIDATE=qr_lq_ltl # mat | qr_rrt | qr_rtr | qr_piv_rrt | qr_piv_rtr | qr_lq_llt | qr_lq_ltl
  export PBJ_QRT=false # PBJ_QRT=false: geqrf/orgqr/ormqr；PBJ_QRT=true: geqrt/gemqrt
  export PBJ_IMPLICIT_Q=false
  export PBJ_MAX_ITER=1000
  export PBJ_ERR=1e-9

  if [[ "${num_proc_ai:-0}" =~ ^[0-9]+$ ]]; then
    if (( num_proc_ai <= 3000 )); then
      export PBJ_BS=256
    elif (( num_proc_ai <= 6000 )); then
      export PBJ_BS=512
    else
      export PBJ_BS=1024
    fi
  else
    export PBJ_BS=256
  fi
  PBJ_EXPORT_ARGS="-x PBJ_CANDIDATE -x PBJ_QRT -x PBJ_IMPLICIT_Q -x PBJ_BS -x PBJ_MAX_ITER -x PBJ_ERR"
fi

echo "[INFO] DIDA_EVD_BACKEND = ${DIDA_EVD_BACKEND}"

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
DIDA_EXE="${DIR}/dida.exe"
if [[ "$ENABLE_NUMA_DUPLICATION" == "1" ]]; then
  echo "[INFO] NUMA duplication enabled: ${DIDA_ROOT}/build/noshared_libraries/numa_*"
  DIDA_EXE="${DIR}/kp-numa-launch.sh"
fi


# ── mpirun ──
COMMON_ARGS="--mca rmaps_rank_file_physical true \
    --mca grpcomm_direct_priority 100 \
    --mca coll_tuned_use_dynamic_rules true \
    --mca coll_tuned_alltoallv_algorithm 1 \
    --mca plm_rsh_agent /usr/bin/ssh \
    --mca plm_rsh_args \"-q -o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null -o LogLevel=ERROR\" \
    -x DIDA_TEST_MXN=0 \
    -x PATH -x LD_LIBRARY_PATH \
    -x UCX_WARN_UNUSED_ENV_VARS=n \
    -x UCX_TLS \
    -x GTC_MSTAGE_DIDA_98 \
    -x GTC_MSTAGE_DIDA_99 \
    -x UCX_NET_DEVICES=roceroh0:1 \
    -x UCX_RC_VERBS_ROCE_LOCAL_SUBNET=y \
    -x UCX_UD_VERBS_ROCE_LOCAL_SUBNET=y \
    -x UCX_RNDV_THRESH=512K \
    -x UCX_UD_VERBS_TX_QUEUE_LEN=1024 \
    -x UCX_UD_VERBS_RX_QUEUE_LEN=32768 \
    -x UCX_UD_VERBS_TIMEOUT=720s \
    -x UCX_RC_TIMEOUT=720s \
    -x UCX_RC_RETRY_COUNT=6 \
    -x OMP_NUM_THREADS -x OMP_PROC_BIND -x OMP_PLACES \
    -x OMP_MAX_ACTIVE_LEVELS -x OMP_DYNAMIC -x OMP_SCHEDULE \
    -x OMP_DISPLAY_AFFINITY -x OMP_WAIT_POLICY \
    -x FENGWU_HBM_SIZE_GB -x FENGWU_MEM_SIZE_GB -x FENGWU_HBM_PAGE_SIZE \
    -x DIDA_HBMPOOL_4K -x DIDA_HBMPOOL_2M -x DIDA_DDRPOOL_4K -x DIDA_DDRPOOL_2M -x DIDA_EVD_USE_HBM \
    -x MY_MEMPOOL_LOG_LEVEL \
    -x DIDA_FUXI_PREC -x DIDA_EVD_BACKEND -x CHEVD_TOL \
    -x DIDA_ROOT -x NUMA_PER_NODE -x ENABLE_NUMA_DUPLICATION \
    -x ntasks_per_node_da -x ntasks_per_node_ai -x num_proc_da -x num_proc_ai \
    ${PBJ_EXPORT_ARGS} \
    -x BINDPROCNIC_NOSHOW=1"

if [[ "${ai_use_python}" == "true" ]]; then
  CMD="mpirun --rankfile ${DIR}/${RFPATH} \
    -n ${num_proc_da} ${COMMON_ARGS} ${DIR}/kp-letkf.sh ${DIR} ${DIDA_EXE} ${DIR}/namelists.input : \
    -n ${num_proc_ai} ${COMMON_ARGS} ${DIR}/kp-ai.sh ${DIR} ${DIDA_PYTHON} ${DIR}/ai_models.py namelists.input"
else
  CMD="mpirun --rankfile ${DIR}/${RFPATH} \
    -n ${num_proc_da} ${COMMON_ARGS} ${DIR}/kp-letkf.sh ${DIR} ${DIDA_EXE} ${DIR}/namelists.input : \
    -n ${num_proc_ai} ${COMMON_ARGS} ${DIR}/kp-ai.sh ${DIR} ${DIDA_EXE} ${DIR}/namelists.input"
fi

echo "=== Running Command ==="
echo "$CMD"
run_step mpirun eval $CMD
