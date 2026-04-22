#!/bin/bash
# Open MPI rankfile 生成。
# kp.sh 通常传入 out_rankfile=${CCS_JOB_ID}-rankfile，避免工作目录内文件名冲突。
# $0 <ccs_alloc_file> <out_rankfile> <nproc_da> <ntpn_da> <nproc_ai> <ntpn_ai> <nnodes_da> <nnodes_ai>
set -euo pipefail

SLOTS_PER_NUMA=${SLOTS_PER_NUMA:-38}

usage() {
  echo "Usage: $0 <ccs_alloc_file> <out_rankfile> <nproc_da> <ntpn_da> <nproc_ai> <ntpn_ai> <nnodes_da> <nnodes_ai>" >&2
  exit 1
}

[[ $# -eq 8 ]] || usage

CCS_ALLOC_FILE=$1
OUT_RANKFILE=$2
NPROC_DA=$3
NT_DA=$4
NPROC_AI=$5
NT_AI=$6
NUM_NODES_DA=$7
NUM_NODES_AI=$8
NUMA_PER_NODE=${NUMA_PER_NODE:-16}
OMP_THREADS=${OMP_NUM_THREADS:-36}

nodes_file=""
cleanup_nodes_file=0

# 支持显式节点列表输入（优先级：NODES_FILE > CCS_NODES_FILE）。
# 格式：每行一个节点名，例如：
#   cn23139
#   cn23140
if [[ -n "${NODES_FILE:-}" ]]; then
  nodes_file="${NODES_FILE}"
else
  nodes_file=$(mktemp)
  cleanup_nodes_file=1
  awk '{print $1}' "${CCS_ALLOC_FILE}" | sort -u > "${nodes_file}"
fi

if [[ ! -f "${nodes_file}" ]]; then
  echo "[ERROR] nodes_file not found: ${nodes_file}" >&2
  exit 1
fi
if [[ $cleanup_nodes_file -eq 1 ]]; then
  trap 'rm -f "${nodes_file}"' EXIT
fi

awk -v nodes_file="${nodes_file}" \
  -v nproc_da="${NPROC_DA}" \
  -v nt_da="${NT_DA}" \
  -v nproc_ai="${NPROC_AI}" \
  -v nt_ai="${NT_AI}" \
  -v num_nodes_da="${NUM_NODES_DA}" \
  -v num_nodes_ai="${NUM_NODES_AI}" \
  -v numa_per_node="${NUMA_PER_NODE}" \
  -v slots_per_numa="${SLOTS_PER_NUMA}" \
  -v omp_threads="${OMP_THREADS}" '
BEGIN {
    node_count = 0
    while ((getline line < nodes_file) > 0) {
        nodes[node_count] = line
        node_count++
    }
    close(nodes_file)

    if (nt_da <= 0 || nt_ai <= 0) {
        print "[ERROR] ntasks_per_node_da/ai 必须 > 0" > "/dev/stderr"
        exit 1
    }
    if ((numa_per_node % nt_da) != 0 || (numa_per_node % nt_ai) != 0) {
        print "[ERROR] ntasks_per_node_da/ai 不能整除 NUMA 数 " numa_per_node > "/dev/stderr"
        exit 1
    }
    if (num_nodes_da < 1 || num_nodes_ai < 1) {
        print "[ERROR] num_nodes_da/num_nodes_ai 必须 >= 1" > "/dev/stderr"
        exit 1
    }
    if (node_count < num_nodes_da + num_nodes_ai) {
        print "[ERROR] 节点数不足: 需要 " num_nodes_da "+" num_nodes_ai " <= 可用 " node_count > "/dev/stderr"
        exit 1
    }
    if (omp_threads > slots_per_numa) {
        print "[ERROR] OMP_NUM_THREADS=" omp_threads " > SLOTS_PER_NUMA=" slots_per_numa > "/dev/stderr"
        exit 1
    }

    step_da = int(numa_per_node / nt_da)
    step_ai = int(numa_per_node / nt_ai)

    rank = 0
    node_idx = 0

    for (cnt = 0; cnt < nproc_da; ) {
        if (node_idx >= num_nodes_da) {
            print "[ERROR] LETKF 进程超出节点池" > "/dev/stderr"; exit 1
        }
        node = nodes[node_idx]
        for (i = 0; i < nt_da && cnt < nproc_da; i++) {
            slot_start = i * step_da * slots_per_numa
            slot_end = slot_start + omp_threads - 1
            printf("rank %d=%s slot=%d-%d\n", rank, node, slot_start, slot_end)
            rank++; cnt++
        }
        node_idx++
    }

    node_idx = num_nodes_da
    for (cnt = 0; cnt < nproc_ai; ) {
        if (node_idx >= num_nodes_da + num_nodes_ai) {
            print "[ERROR] AI 进程超出节点池" > "/dev/stderr"; exit 1
        }
        node = nodes[node_idx]
        for (i = 0; i < nt_ai && cnt < nproc_ai; i++) {
            slot_start = i * step_ai * slots_per_numa
            slot_end = slot_start + omp_threads - 1
            printf("rank %d=%s slot=%d-%d\n", rank, node, slot_start, slot_end)
            rank++; cnt++
        }
        node_idx++
    }
}
' > "${OUT_RANKFILE}"
