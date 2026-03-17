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
export KML_BLAS_USE_HBM=1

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

COMMON_ARGS="--mca rmaps_rank_file_physical true \
    --mca grpcomm_direct_priority 100 \
    --mca coll_tuned_use_dynamic_rules true \
    --mca coll_tuned_alltoallv_algorithm 1\
    --mca plm_rsh_agent /usr/bin/ssh \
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

# 大页设置工具函数：mpirun -npernode 1 在所有节点上并行执行
HUGEPAGE_PROXY="/home/share/zhouyongxiao/share/performance_tune"
set_hugepage_all_nodes() {
    mpirun -npernode 1 bash -c "cd $HUGEPAGE_PROXY && ./root_proxy hugepage.sh $* quiet"
}

# 设置大页（仅当 KML_BLAS_USE_HBM=1 时，所有节点）
if [[ "${KML_BLAS_USE_HBM:-0}" == "1" ]]; then
    echo "=== KML_BLAS_USE_HBM=1: Setting hugepage on ${#nodes[@]} nodes: ${nodes[*]} ==="
    set_hugepage_all_nodes 0 0 0 0 0 2044 0 0
    echo "=== Setting hugepage Finished ==="
    HUGEPAGE_ENABLED=1
else
    echo "=== KML_BLAS_USE_HBM not set or 0: Disabling hugepage ==="
    set_hugepage_all_nodes 0 0 0 0 0 0 0 0
    echo "=== Disabling hugepage Finished ==="
    HUGEPAGE_ENABLED=0
fi


# --- 构造运行命令 ---
if [[ "$ai_use_python" == "true" ]]; then
    # MPMD 模式：DA + AI；Python 从 namelist 路径自读配置
    CMD="mpirun --rankfile ${RFPATH} \
        -n $num_proc_da $LETKF_MPI_RUN_ARGS $COMMON_ARGS ./dida.exe ./namelists.input : \
        -n $num_proc_ai $AI_MPI_RUN_ARGS $COMMON_ARGS /home/share/zhouyongxiao/miniconda3/envs/torch2.9/bin/python ./$py_script \"$namelist_path\""
else
    # 纯 DA 模式
    # 如果此时 num_proc 对应的 rankfile 不同，请确保 RFPATH 正确
    CMD="mpirun --rankfile ${RFPATH} -n $num_proc $COMMON_ARGS ./dida.exe ./namelists.input"
fi

echo "=== Running Command ==="
echo "$CMD"
eval $CMD
echo "=== Running Finished ==="

# 关闭大页（仅当之前开启过，所有节点）
if [[ "$HUGEPAGE_ENABLED" == "1" ]]; then
    echo "=== Closing hugepage on ${#nodes[@]} nodes ==="
    set_hugepage_all_nodes 0 0 0 0 0 0 0 0
    echo "=== Closing hugepage Finished ==="
fi

