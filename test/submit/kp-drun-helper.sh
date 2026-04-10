#!/bin/bash
set -euo pipefail

# 用法:
#   kp-drun-helper.sh JOB_RUNDIR DIDA_EXE
JOB_RUNDIR="$1"
DIDA_EXE="$2"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd -P)"
LETKF_WRAPPER="${SCRIPT_DIR}/kp-letkf.sh"
AI_WRAPPER="${SCRIPT_DIR}/kp-ai.sh"

get_env_with_fallback() {
  local primary="$1"
  local fallback="$2"
  local default="${3:-}"
  if [[ -n "${!primary:-}" ]]; then
    printf '%s' "${!primary}"
  elif [[ -n "${!fallback:-}" ]]; then
    printf '%s' "${!fallback}"
  else
    printf '%s' "${default}"
  fi
}

GLOBAL_RANK="$(get_env_with_fallback CCS_JOB_STEP_RANK OMPI_COMM_WORLD_RANK)"
WORLD_SIZE="$(get_env_with_fallback CCS_JOB_STEP_SIZE OMPI_COMM_WORLD_SIZE)"
LOCAL_RANK="$(get_env_with_fallback CCS_JOB_STEP_LOCAL_RANK OMPI_COMM_WORLD_LOCAL_RANK)"
LOCAL_SIZE="$(get_env_with_fallback CCS_JOB_STEP_LOCAL_SIZE OMPI_COMM_WORLD_LOCAL_SIZE)"
NODE_RANK="$(get_env_with_fallback CCS_JOB_STEP_NODE_RANK OMPI_COMM_WORLD_NODE_RANK)"

if [[ -z "${GLOBAL_RANK}" ]]; then
  echo "[kp-drun-helper] Cannot determine global rank from CCS_JOB_STEP_RANK/OMPI_COMM_WORLD_RANK" >&2
  exit 1
fi

# 给下游脚本统一补齐 OMPI 变量，兼容原有逻辑
export OMPI_COMM_WORLD_RANK="${OMPI_COMM_WORLD_RANK:-${GLOBAL_RANK}}"
export OMPI_COMM_WORLD_SIZE="${OMPI_COMM_WORLD_SIZE:-${WORLD_SIZE}}"
export OMPI_COMM_WORLD_LOCAL_RANK="${OMPI_COMM_WORLD_LOCAL_RANK:-${LOCAL_RANK}}"
export OMPI_COMM_WORLD_LOCAL_SIZE="${OMPI_COMM_WORLD_LOCAL_SIZE:-${LOCAL_SIZE}}"
export OMPI_COMM_WORLD_NODE_RANK="${OMPI_COMM_WORLD_NODE_RANK:-${NODE_RANK}}"

num_proc_da="${num_proc_da:-0}"
if ! [[ "${num_proc_da}" =~ ^[0-9]+$ ]]; then
  echo "[kp-drun-helper] num_proc_da is not numeric: ${num_proc_da}" >&2
  exit 1
fi

if (( GLOBAL_RANK < num_proc_da )); then
  exec "${LETKF_WRAPPER}" "${JOB_RUNDIR}" "${DIDA_EXE}" "${JOB_RUNDIR}/namelists.input"
else
  exec "${AI_WRAPPER}" "${JOB_RUNDIR}" "${DIDA_EXE}" "${JOB_RUNDIR}/namelists.input"
fi
