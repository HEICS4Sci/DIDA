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

# KML BLAS 使用 HBM (需要设置大页)
# 注意：设置为 1 会自动在作业开始时配置大页，结束时清理
# 如果不需要 HBM 和大页，注释掉或设为 0
export KML_BLAS_USE_HBM=0
# --- Wrapper 开关：设为 1 启用 wrapper（大页 setup/teardown），设为 0 直接启动程序 ---
export ENABLE_WRAPPER=0

# --- NUMA 独立副本：1 时在 mpirun 前调用 numa_duplication.sh，并按 rank 选择 noshared_libraries/numa_*/dida.exe
# numa_duplication.sh 依赖当前目录下存在 ./patchelf（与脚本内一致）
export ENABLE_NUMA_DUPLICATION=1

ulimit -s unlimited
ulimit -c unlimited

KP_SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# 获取所有节点列表并存入数组
nodes=($(awk '{print $1}' ${CCS_ALLOC_FILE} | sort -u))

# 初始化 Rankfile
LETKF_RFPATH=${CCS_JOB_ID}-letkf-rankfile
AI_RFPATH=${CCS_JOB_ID}-ai-rankfile
GLOBAL_RANK=0
curr_node_idx=0

# 与下方 rankfile 中 TARGET_NUMA 一致：STEP=16/ntasks，slot 绑定在对应 NUMA
write_rankfile_slots() {
    local outfile=$1 nproc=$2 ntasks=$3
    local count=0 STEP TARGET_NUMA
    : >"$outfile"
    while [ $count -lt $nproc ]; do
        NODE=${nodes[$curr_node_idx]}
        STEP=$((16 / ntasks))
        for ((i = 0; i < ntasks && count < nproc; i++)); do
            TARGET_NUMA=$((i * STEP))
            echo "rank $GLOBAL_RANK=$NODE slot=$(($TARGET_NUMA * 38))-$((TARGET_NUMA * 38 + 35))" >>"$outfile"
            GLOBAL_RANK=$((GLOBAL_RANK + 1))
            count=$((count + 1))
        done
        curr_node_idx=$((curr_node_idx + 1))
    done
}

# --- 1./2. 生成 Rankfile（LETKF + AI）并合并 ---
echo "=== rankfile begin $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
write_rankfile_slots "${LETKF_RFPATH}" "$num_proc_da" "$ntasks_per_node_da"

# --- 2. 生成 AI Rankfile ---
# 注意：AI 的起始节点索引紧接在 DA 节点之后
write_rankfile_slots "${AI_RFPATH}" "$num_proc_ai" "$ntasks_per_node_ai"

# echo "Rankfiles generated: DA nodes: $num_nodes_da, AI nodes: $num_nodes_ai"
RFPATH=${CCS_JOB_ID}-rankfile
cat ${LETKF_RFPATH} ${AI_RFPATH} >${RFPATH}
echo "=== rankfile end   $(date '+%Y-%m-%d %H:%M:%S.%N') ==="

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
    -x UCX_TLS=sm,rc \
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
    -x KML_BLAS_USE_HBM \
    -x BINDPROCNIC_NOSHOW=1"

LETKF_MPI_RUN_ARGS=""
AI_MPI_RUN_ARGS=""

# --- 生成 wrapper 脚本：大页 setup/teardown + 执行实际程序 ---
HUGEPAGE_PROXY="/home/share/zhouyongxiao/share/performance_tune"
WRAPPER=${CCS_JOB_ID}-wrapper.sh
if [[ "$ENABLE_WRAPPER" == "1" ]]; then
cat > ${WRAPPER} << WRAPPER_EOF
#!/bin/bash
HPFLAG="/tmp/dida_hugepage_\$(hostname).ready"
if [[ "\${KML_BLAS_USE_HBM:-0}" == "1" ]]; then
    if [[ "\${OMPI_COMM_WORLD_RANK}" == "0" ]]; then
        echo "=== KML_BLAS_USE_HBM=1: Setting hugepage on all nodes ==="
    fi
    if [[ "\${OMPI_COMM_WORLD_LOCAL_RANK}" == "0" ]]; then
        rm -f \${HPFLAG}
        (cd ${HUGEPAGE_PROXY} && ./root_proxy hugepage.sh 0 0 0 0 0 2044 0 0 quiet)
        touch \${HPFLAG}
    else
        while [[ ! -f \${HPFLAG} ]]; do sleep 0.1; done
    fi
    if [[ "\${OMPI_COMM_WORLD_RANK}" == "0" ]]; then
        echo "=== Setting hugepage Finished \$(date '+%Y-%m-%d %H:%M:%S.%N') ==="
    fi
fi
"\$@"
EXIT_CODE=\$?
if [[ "\${KML_BLAS_USE_HBM:-0}" == "1" ]]; then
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
else
    WRAPPER_PREFIX=""
fi

# --- NUMA 副本 + 启动器：用 taskset(8)/proc 读本进程 CPU 亲和性，最小编号 /38 得 NUMA 目录（不读 rankfile）---
DIDA_EXE="./dida.exe"
if [[ "${ENABLE_NUMA_DUPLICATION}" == "1" ]]; then
    echo "=== NUMA duplication begin $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
    NUMA_DUP_SH="${KP_SCRIPT_DIR}/numa_duplication.sh"
    if [[ ! -f "${NUMA_DUP_SH}" ]]; then
        echo "[ERROR] ENABLE_NUMA_DUPLICATION=1 但未找到 ${NUMA_DUP_SH}" >&2
        exit 1
    fi
    if [[ ! -f "./patchelf" ]]; then
        echo "[WARN] 当前目录无 ./patchelf，numa_duplication.sh 可能失败（请将 patchelf 放到作业目录或 PATH）" >&2
    fi
    echo "=== NUMA duplication: ${NUMA_DUP_SH} ./dida.exe ==="
    bash "${NUMA_DUP_SH}" ./dida.exe

    DIDA_NUMA_LAUNCHER=${CCS_JOB_ID}-dida-numa-launch.sh
    JOB_RUNDIR=$(pwd)
    cat >"${DIDA_NUMA_LAUNCHER}" <<EOF
#!/bin/bash
# CPU/NUMA：优先 taskset -p -c（sched_getaffinity），否则 /proc/self/status 的 Cpus_allowed_list；取 CPU 最小编号 /38 -> nu
rank=\${OMPI_COMM_WORLD_RANK:-0}
RUNDIR="${JOB_RUNDIR}"
affinity_raw=""
cpu_list_str=""
taskset_out=\$(taskset -pc \$\$ 2>/dev/null) && affinity_raw=\$taskset_out
if [[ -n "\$affinity_raw" ]]; then
  cpu_list_str=\$(echo "\$affinity_raw" | sed 's/.*:[[:space:]]*//')
  # echo "[dida-numa] taskset -pc \$\$ => \${affinity_raw}" >&2
else
  proc_line=\$(grep '^Cpus_allowed_list:' /proc/self/status 2>/dev/null || true)
  affinity_raw=\$proc_line
  cpu_list_str=\$(echo "\$proc_line" | awk '{print \$2}')
  # echo "[dida-numa] /proc/self/status => \${proc_line}" >&2
fi
if [[ -z "\$cpu_list_str" ]]; then
  # echo "[dida-numa] ERROR: 无法取得 CPU 列表（无 taskset 或 Cpus_allowed_list 为空）" >&2
  exit 1
fi
min_cpu=\$(echo "\$cpu_list_str" | grep -oE '[0-9]+' | sort -n | head -1)
if [[ -z "\$min_cpu" ]]; then
  # echo "[dida-numa] ERROR: 无法从 CPU 列表解析数字: cpu_list_str=\$cpu_list_str" >&2
  exit 1
fi
nu=\$((min_cpu / 38))
DIDA_PATH="\${RUNDIR}/noshared_libraries/numa_\${nu}/dida.exe"
# echo "[dida-numa] host=\$(hostname) OMPI_COMM_WORLD_RANK=\${rank} min_cpu=\${min_cpu} nu=\${nu} DIDA=\${DIDA_PATH}" >&2
exec "\$DIDA_PATH" "\$@"
EOF
    chmod +x "${DIDA_NUMA_LAUNCHER}"
    DIDA_EXE="./${DIDA_NUMA_LAUNCHER}"
    echo "=== NUMA duplication end   $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
fi

# --- 构造运行命令 ---
if [[ "$ai_use_python" == "true" ]]; then
    CMD="mpirun --rankfile ${RFPATH} \
        -n $num_proc_da $LETKF_MPI_RUN_ARGS $COMMON_ARGS ${WRAPPER_PREFIX} ${DIDA_EXE} ./namelists.input : \
        -n $num_proc_ai $AI_MPI_RUN_ARGS $COMMON_ARGS ${WRAPPER_PREFIX} /home/share/zhouyongxiao/miniconda3/envs/torch2.9/bin/python ./$py_script \"$namelist_path\""
else
    CMD="mpirun --rankfile ${RFPATH} -n $num_proc $COMMON_ARGS ${WRAPPER_PREFIX} ${DIDA_EXE} ./namelists.input"
fi

echo "=== Running Command ==="
echo "$CMD"
echo "=== Start $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
eval $CMD
echo "=== Running Finished $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
