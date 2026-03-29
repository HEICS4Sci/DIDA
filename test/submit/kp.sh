#!/bin/bash
#DSUB --mpi hmpi

# source /work_ssd/software/HPCKit/latest/setvars.sh --use-bisheng --force
#echo `/usr/bin/env`

export OMP_NUM_THREADS=36  # 根据需要设置
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_MAX_ACTIVE_LEVELS=1
export OMP_DYNAMIC=false
export OMP_SCHEDULE=static
export OMP_DISPLAY_AFFINITY=FALSE
# export OMPI_MCA_rmaps_base_mapping_policy=numa      # 映射策略按 NUMA 节点
# export OMPI_MCA_rmaps_base_ppr=1                    # 每个 NUMA 节点一个进程
# export OMPI_MCA_hwloc_base_binding_policy=numa      # 绑定到 NUMA 节点
export OMPI_MCA_rmaps_base_display_map=0            # 打印绑定信息
export OMP_WAIT_POLICY=active

# --- KML BLAS HBM：由下方 wrapper 按 MPI rank 设置（rank < num_proc_da → LETKF=1；否则 AI=0）---
#
# --- Wrapper：始终使用。大页行为由 HBM_WRAPPER_MODE 决定 ---
#   HBM_WRAPPER_MODE=0 — 运行前将大页清零（root_proxy 全 0），退出时不处理
#   HBM_WRAPPER_MODE=1 — 运行前配置大页（hugepage.sh 2044），退出时关闭脚本
export HBM_WRAPPER_MODE=1

# --- NUMA 独立副本：1 时在 mpirun 前调用 numa_duplication.sh，并按 rank 选择 noshared_libraries/numa_*/dida.exe
# numa_duplication.sh 依赖当前目录下存在 ./patchelf（与脚本内一致）
export ENABLE_NUMA_DUPLICATION=1

export FENGWU_HBM_SIZE_GB=1.5
export FENGWU_MEM_SIZE_GB=6

# --- DIDA LETKF HBM 大页池（letkf_init 中 mmap，与 Fengwu 的 FENGWU_* 独立；当前业务未使用池中空间）---
# 未设置或非法则跳过申请；需要时可在作业里 export DIDA_HBM_SIZE_GB=1.0（单位 GiB）
# export DIDA_HBM_SIZE_GB="${DIDA_HBM_SIZE_GB:-}"
export DIDA_HBM_SIZE_GB=0.5

ulimit -s unlimited
ulimit -c unlimited

KP_SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# 初始化 Rankfile
RFPATH=${CCS_JOB_ID}-rankfile

# --- 1./2. 生成 Rankfile（LETKF + AI）并合并 ---
echo "=== rankfile begin $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
nodes_file=$(mktemp)
awk '{print $1}' "${CCS_ALLOC_FILE}" | sort -u > "${nodes_file}"

# 与下方 rankfile 中 TARGET_NUMA 一致：STEP=16/ntasks，slot 绑定在对应 NUMA
awk -v nodes_file="${nodes_file}" \
    -v nproc_da="${num_proc_da}" \
    -v nt_da="${ntasks_per_node_da}" \
    -v nproc_ai="${num_proc_ai}" \
    -v nt_ai="${ntasks_per_node_ai}" \
    -v numa_per_node=16 \
    -v slots_per_numa=38 '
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

    step_da = int(numa_per_node / nt_da)
    step_ai = int(numa_per_node / nt_ai)

    rank = 0
    node_idx = 0

    # --- 1. 生成 LETKF Rankfile ---
    for (cnt = 0; cnt < nproc_da; ) {
        node = nodes[node_idx]
        for (i = 0; i < nt_da && cnt < nproc_da; i++) {
            target_numa = i * step_da
            slot_start = target_numa * slots_per_numa
            slot_end = slot_start + slots_per_numa - 3
            printf("rank %d=%s slot=%d-%d\n", rank, node, slot_start, slot_end)
            rank++; cnt++
        }
        node_idx++
    }

    # --- 2. 生成 AI Rankfile ---
    # 注意：AI 的起始节点索引紧接在 DA 节点之后
    for (cnt = 0; cnt < nproc_ai; ) {
        node = nodes[node_idx]
        for (i = 0; i < nt_ai && cnt < nproc_ai; i++) {
            target_numa = i * step_ai
            slot_start = target_numa * slots_per_numa
            slot_end = slot_start + slots_per_numa - 3
            printf("rank %d=%s slot=%d-%d\n", rank, node, slot_start, slot_end)
            rank++; cnt++
        }
        node_idx++
    }
}
' > "${RFPATH}"
rm -f "${nodes_file}"

echo "Rankfiles generated: DA nodes: $num_nodes_da, AI nodes: $num_nodes_ai"
echo "=== rankfile end   $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
    # -x UCX_TLS=sm,ud \
    # -x UCX_NET_DEVICES=roceroh0:1 \

    # plm_rsh：-q 抑制 “Permanently added … known hosts”；LogLevel=ERROR 减少 ssh 诊断输出
COMMON_ARGS="--mca rmaps_rank_file_physical true \
    --mca grpcomm_direct_priority 100 \
    --mca coll_tuned_use_dynamic_rules true \
    --mca coll_tuned_alltoallv_algorithm 1\
    --mca plm_rsh_agent /usr/bin/ssh \
    --mca plm_rsh_args \"-q -o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null -o LogLevel=ERROR\" \
    -x DIDA_TEST_MXN=0 \
    -x PATH \
    -x LD_LIBRARY_PATH \
    -x UCX_WARN_UNUSED_ENV_VARS=n \
    -x UCX_TLS=sm,rc \
    -x UCX_NET_DEVICES=roceroh0:1 \
    -x UCX_RC_VERBS_ROCE_LOCAL_SUBNET=y \
    -x UCX_UD_VERBS_ROCE_LOCAL_SUBNET=y \
    -x UCX_RNDV_THRESH=512K \
    -x UCX_UD_VERBS_TX_QUEUE_LEN=1024 \
    -x UCX_UD_VERBS_RX_QUEUE_LEN=32768 \
    -x UCX_UD_VERBS_TIMEOUT=2400s \
    -x UCX_RC_TIMEOUT=2400s \
    -x UCX_RC_RETRY_COUNT=6 \
    -x OMP_NUM_THREADS \
    -x OMP_PROC_BIND \
    -x OMP_PLACES \
    -x OMP_MAX_ACTIVE_LEVELS \
    -x OMP_DYNAMIC \
    -x OMP_SCHEDULE \
    -x OMP_DISPLAY_AFFINITY \
    -x OMP_WAIT_POLICY \
    -x HBM_WRAPPER_MODE \
    -x FENGWU_HBM_SIZE_GB \
    -x FENGWU_MEM_SIZE_GB \
    -x DIDA_HBM_SIZE_GB \
    -x BINDPROCNIC_NOSHOW=1"

# --- 生成 wrapper：大页 + 按全局 rank 设置 KML_BLAS_USE_HBM，再 exec 实际程序 ---
# rank 0 .. num_proc_da-1 为 LETKF（=1）；rank >= num_proc_da 为 AI（=0），与 rankfile 中 DA 段/AI 段顺序一致
HUGEPAGE_PROXY="/home/share/zhouyongxiao/share/performance_tune"
WRAPPER=${CCS_JOB_ID}-wrapper.sh
cat > ${WRAPPER} << WRAPPER_EOF
#!/bin/bash
HPFLAG="/tmp/dida_hugepage_\$(hostname).ready"
MODE="\${HBM_WRAPPER_MODE:-1}"

if [[ "\$MODE" == "1" ]]; then
    if [[ "\${OMPI_COMM_WORLD_RANK}" == "0" ]]; then
        echo "=== HBM_WRAPPER_MODE=1: Setting hugepage on all nodes ==="
    fi
    if [[ "\${OMPI_COMM_WORLD_LOCAL_RANK}" == "0" ]]; then
        rm -f \${HPFLAG}
        (cd ${HUGEPAGE_PROXY} && ./root_proxy hugepage.sh 0 0 0 0 0 2044 0 0)
        touch \${HPFLAG}
    else
        while [[ ! -f \${HPFLAG} ]]; do sleep 0.1; done
    fi
    if [[ "\${OMPI_COMM_WORLD_RANK}" == "0" ]]; then
        echo "=== Setting hugepage Finished \$(date '+%Y-%m-%d %H:%M:%S.%N') ==="
    fi
elif [[ "\$MODE" == "0" ]]; then
    if [[ "\${OMPI_COMM_WORLD_RANK}" == "0" ]]; then
        echo "=== HBM_WRAPPER_MODE=0: Clearing hugepage before run (no teardown on exit) ==="
    fi
    if [[ "\${OMPI_COMM_WORLD_LOCAL_RANK}" == "0" ]]; then
        rm -f \${HPFLAG}
        (cd ${HUGEPAGE_PROXY} && ./root_proxy hugepage.sh 0 0 0 0 0 0 0 0 quiet)
        touch \${HPFLAG}
    else
        while [[ ! -f \${HPFLAG} ]]; do sleep 0.1; done
    fi
    if [[ "\${OMPI_COMM_WORLD_RANK}" == "0" ]]; then
        echo "=== Hugepage clear finished \$(date '+%Y-%m-%d %H:%M:%S.%N') ==="
    fi
fi
# 同一 EXE：按全局 rank 区分 LETKF / AI（最后一个 LETKF rank 为 num_proc_da-1）
rank=\${OMPI_COMM_WORLD_RANK:-0}
if [[ "\$rank" -ge ${num_proc_da} ]]; then
    export KML_BLAS_USE_HBM=0
else
    export KML_BLAS_USE_HBM=1
fi
"\$@"
EXIT_CODE=\$?
if [[ "\$MODE" == "1" ]]; then
    if [[ "\${OMPI_COMM_WORLD_RANK}" == "0" ]]; then
        echo "=== Closing hugepage on all nodes ==="
    fi
    if [[ "\${OMPI_COMM_WORLD_LOCAL_RANK}" == "0" ]]; then
        (cd ${HUGEPAGE_PROXY} && ./root_proxy hugepage.sh 0 0 0 0 0 0 0 0 quiet)
        rm -f \${HPFLAG}
    fi
    if [[ "\${OMPI_COMM_WORLD_RANK}" == "0" ]]; then
        echo "=== Closing hugepage Finished ==="
    fi
fi
exit \$EXIT_CODE
WRAPPER_EOF
chmod +x ${WRAPPER}
WRAPPER_PREFIX="./${WRAPPER}"

# --- NUMA 副本 + 启动器：用 taskset(8)/proc 读本进程 CPU 亲和性，最小编号 /38 得 NUMA 目录（不读 rankfile）---
DIDA_EXE="./dida.exe"
if [[ "${ENABLE_NUMA_DUPLICATION}" == "1" ]]; then
    echo "=== NUMA duplication begin $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
    DIDA_NUMA_LAUNCHER=${CCS_JOB_ID}-dida-numa-launch.sh
    JOB_RUNDIR=$(pwd)
    NUMA_ROOT_DIR="${JOB_RUNDIR}/../../build/noshared_libraries"
    if [[ ! -d "${NUMA_ROOT_DIR}" ]]; then
        echo "[ERROR] 未找到目录: ${NUMA_ROOT_DIR}" >&2
        echo "[ERROR] 请先在 build 目录完成 numa_duplication 生成后再运行。" >&2
        exit 1
    fi
    cat >"${DIDA_NUMA_LAUNCHER}" <<EOF
#!/bin/bash
# CPU/NUMA：优先 taskset -p -c（sched_getaffinity），否则 /proc/self/status 的 Cpus_allowed_list；取 CPU 最小编号 /38 -> nu
rank=\${OMPI_COMM_WORLD_RANK:-0}
RUNDIR="${JOB_RUNDIR}"
NUMA_ROOT_DIR="${NUMA_ROOT_DIR}"
affinity_raw=""
cpu_list_str=""
taskset_out=\$(taskset -pc \$\$ 2>/dev/null) && affinity_raw=\$taskset_out
if [[ -n "\$affinity_raw" ]]; then
  cpu_list_str=\$(echo "\$affinity_raw" | sed 's/.*:[[:space:]]*//')
#  echo "[dida-numa] taskset -pc \$\$ => \${affinity_raw}" >&2
else
  proc_line=\$(grep '^Cpus_allowed_list:' /proc/self/status 2>/dev/null || true)
  affinity_raw=\$proc_line
  cpu_list_str=\$(echo "\$proc_line" | awk '{print \$2}')
#  echo "[dida-numa] /proc/self/status => \${proc_line}" >&2
fi
if [[ -z "\$cpu_list_str" ]]; then
#  echo "[dida-numa] ERROR: 无法取得 CPU 列表（无 taskset 或 Cpus_allowed_list 为空）" >&2
  exit 1
fi
min_cpu=\$(echo "\$cpu_list_str" | grep -oE '[0-9]+' | sort -n | head -1)
if [[ -z "\$min_cpu" ]]; then
#  echo "[dida-numa] ERROR: 无法从 CPU 列表解析数字: cpu_list_str=\$cpu_list_str" >&2
  exit 1
fi
nu=\$((min_cpu / 38))
DIDA_PATH="\${NUMA_ROOT_DIR}/numa_\${nu}/dida.exe"
# echo "[dida-numa] host=\$(hostname) OMPI_COMM_WORLD_RANK=\${rank} min_cpu=\${min_cpu} nu=\${nu} DIDA=\${DIDA_PATH}" >&2
exec "\$DIDA_PATH" "\$@"
EOF
    chmod +x "${DIDA_NUMA_LAUNCHER}"
    DIDA_EXE="./${DIDA_NUMA_LAUNCHER}"
    echo "=== NUMA duplication end   $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
fi

# --- 构造运行命令（LETKF+AI 同一 dida.exe 时：总 rank = num_proc_da+num_proc_ai，wrapper 内按 rank 设 HBM）---
NPROC_TOTAL=$((num_proc_da + num_proc_ai))
if [[ "$ai_use_python" == "true" ]]; then
    CMD="mpirun --rankfile ${RFPATH} \
        -n $num_proc_da $COMMON_ARGS ${WRAPPER_PREFIX} ${DIDA_EXE} ./namelists.input : \
        -n $num_proc_ai $COMMON_ARGS ${WRAPPER_PREFIX} /home/share/zhouyongxiao/miniconda3/envs/torch2.9/bin/python ./$py_script \"$namelist_path\""
else
    CMD="mpirun --rankfile ${RFPATH} -n ${NPROC_TOTAL} $COMMON_ARGS ${WRAPPER_PREFIX} ${DIDA_EXE} ./namelists.input"
fi

echo "=== Running Command ==="
echo "$CMD"
echo "=== Start $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
eval $CMD
echo "=== Running Finished $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
