#!/bin/bash

set -euo pipefail

# 仅节点内 local rank 0 执行检查，其它进程直接退出
if [[ "${CCS_JOB_STEP_LOCAL_RANK:-}" != "0" ]]; then
    exit 0
fi

HOST_TAG="${HOSTNAME:-$(hostname)}"
ts() { date '+%Y-%m-%d %H:%M:%S.%N'; }
echo "=== [${HOST_TAG}] DIDA-START $(ts) ==="

cd /work_ssd/software/performance_tune && ./root_proxy node_reset.sh

# 基于 numastat -m 的 MemUsed(MB) 快速检查:
# - node0~15 (DDR):  MemUsed > 100 GB 视为超限
# - node16~31 (HBM): MemUsed > 200 MB 视为超限
#
# 超限时输出超限 node 编号列表并返回非 0:
#   nodelist: 3,7,16

DDR_LIMIT_MB=102400
HBM_LIMIT_MB=200
NODE_START=0
NODE_END=31

if ! command -v numastat >/dev/null 2>&1; then
    echo "ERROR: numastat command not found" >&2
    exit 2
fi

read -r used_line < <(numastat -m | awk '/^[[:space:]]*MemUsed[[:space:]]/ {for (i=2; i<=33; i++) printf("%s%s", $i, (i<33 ? " " : "\n")); exit}')
if [[ -z "${used_line:-}" ]]; then
    echo "ERROR: failed to parse MemUsed from numastat -m" >&2
    exit 2
fi

read -r -a used_mb <<< "${used_line}"
if [[ ${#used_mb[@]} -lt 32 ]]; then
    echo "ERROR: MemUsed columns are less than 32 nodes" >&2
    exit 2
fi

over_nodes=()
over_entries=()
for ((node=NODE_START; node<=NODE_END; node++)); do
    val="${used_mb[$node]}"
    if (( node <= 15 )); then
        if awk -v a="${val}" -v b="${DDR_LIMIT_MB}" 'BEGIN {exit !(a>b)}'; then
            over_nodes+=("${node}")
            over_entries+=("node${node}:${val}MB")
        fi
    else
        if awk -v a="${val}" -v b="${HBM_LIMIT_MB}" 'BEGIN {exit !(a>b)}'; then
            over_nodes+=("${node}")
            over_entries+=("node${node}:${val}MB")
        fi
    fi
done

if (( ${#over_nodes[@]} > 0 )); then
    host="$(hostname)"
    nodelist=$(IFS=,; echo "${over_nodes[*]}")
    overmem=$(IFS=,; echo "${over_entries[*]}")
    echo "[fail] hostname=${host} nodelist=${nodelist} overmem=${overmem}" >&2
    exit 1
fi

echo "[pass] hostname=$(hostname) nodelist=none overmem=none"
