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

ulimit -s unlimited
ulimit -c unlimited

# 获取所有节点列表并存入数组
nodes=($(awk '{print $1}' ${CCS_ALLOC_FILE} | sort -u))

# 初始化 Rankfile
LETKF_RFPATH=${CCS_JOB_ID}-letkf-rankfile
AI_RFPATH=${CCS_JOB_ID}-ai-rankfile
> ${LETKF_RFPATH}
> ${AI_RFPATH}

GLOBAL_RANK=0

# --- 1. 生成 LETKF Rankfile ---
curr_node_idx=0
da_count=0
while [ $da_count -lt $num_proc_da ]; do
    NODE=${nodes[$curr_node_idx]}
    STEP=$(( 16 / ntasks_per_node_da ))
    
    for (( i=0; i<$ntasks_per_node_da && $da_count<$num_proc_da; i++ )); do
        TARGET_NUMA=$(( i * STEP ))
        echo "rank $GLOBAL_RANK=$NODE slot=$(($TARGET_NUMA * 38))-$((TARGET_NUMA * 38 + 35))" >> ${LETKF_RFPATH}
        GLOBAL_RANK=$((GLOBAL_RANK + 1))
        da_count=$((da_count + 1))
    done
    curr_node_idx=$((curr_node_idx + 1))
done

# --- 2. 生成 AI Rankfile ---
# 注意：AI 的起始节点索引紧接在 DA 节点之后
ai_count=0
while [ $ai_count -lt $num_proc_ai ]; do
    NODE=${nodes[$curr_node_idx]}
    STEP=$(( 16 / ntasks_per_node_ai ))
    
    for (( i=0; i<$ntasks_per_node_ai && $ai_count<$num_proc_ai; i++ )); do
        TARGET_NUMA=$(( i * STEP ))
        echo "rank $GLOBAL_RANK=$NODE slot=$(($TARGET_NUMA * 38))-$((TARGET_NUMA * 38 + 35))" >> ${AI_RFPATH}
        GLOBAL_RANK=$((GLOBAL_RANK + 1))
        ai_count=$((ai_count + 1))
    done
    curr_node_idx=$((curr_node_idx + 1))
done

# echo "Rankfiles generated: DA nodes: $num_nodes_da, AI nodes: $num_nodes_ai"
RFPATH=${CCS_JOB_ID}-rankfile
cat ${LETKF_RFPATH} ${AI_RFPATH} > ${RFPATH}

    # --mca plm_rsh_args \"-o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null -o LogLevel=ERROR\" \
COMMON_ARGS="--mca rmaps_rank_file_physical true \
    --mca grpcomm_direct_priority 100 \
    --mca coll_tuned_use_dynamic_rules true \
    --mca coll_tuned_alltoallv_algorithm 1\
    --mca plm_rsh_agent /usr/bin/ssh \
    --mca plm_rsh_args \"-o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null \" \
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

# --- 构造运行命令 ---
if [[ "$ai_use_python" == "true" ]]; then
    CMD="mpirun --rankfile ${RFPATH} \
        -n $num_proc_da $LETKF_MPI_RUN_ARGS $COMMON_ARGS ${WRAPPER_PREFIX} ./dida.exe ./namelists.input : \
        -n $num_proc_ai $AI_MPI_RUN_ARGS $COMMON_ARGS ${WRAPPER_PREFIX} /home/share/zhouyongxiao/miniconda3/envs/torch2.9/bin/python ./$py_script \"$namelist_path\""
else
    CMD="mpirun --rankfile ${RFPATH} -n $num_proc $COMMON_ARGS ${WRAPPER_PREFIX} ./dida.exe ./namelists.input"
fi

echo "=== Running Command ==="
echo "$CMD"
echo "=== Start $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
eval $CMD
echo "=== Running Finished $(date '+%Y-%m-%d %H:%M:%S.%N') ==="

