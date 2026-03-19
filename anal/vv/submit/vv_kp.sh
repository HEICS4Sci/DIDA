#!/bin/bash
#DSUB --mpi hmpi
#DSUB -R "cpu=38"

ulimit -s unlimited
ulimit -c unlimited

export OMP_NUM_THREADS=36  # 根据需要设置
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_MAX_ACTIVE_LEVELS=1
export OMP_DYNAMIC=false
export OMP_SCHEDULE=static
export OMP_DISPLAY_AFFINITY=FALSE
export OMPI_MCA_rmaps_base_display_map=0            # 打印绑定信息

# 获取所有节点列表并存入数组
nodes=($(awk '{print $1}' ${CCS_ALLOC_FILE} | sort -u))

# 初始化 Rankfile
RFPATH=${CCS_JOB_ID}-rankfile
> ${RFPATH}

GLOBAL_RANK=0

curr_node_idx=0
vv_count=0
while [ $vv_count -lt $vv_num_proc ]; do
    NODE=${nodes[$curr_node_idx]}
    STEP=1
    
    for (( i=0; i<16 && $vv_count<$vv_num_proc; i++ )); do
        TARGET_NUMA=$(( i * STEP ))
        echo "rank $GLOBAL_RANK=$NODE slot=$(($TARGET_NUMA * 38))-$((TARGET_NUMA * 38 + 35))" >> ${RFPATH}
        GLOBAL_RANK=$((GLOBAL_RANK + 1))
        vv_count=$((vv_count + 1))
    done
    curr_node_idx=$((curr_node_idx + 1))
done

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
    -x BINDPROCNIC_NOSHOW=1"

mpirun --rankfile ${RFPATH} ${COMMON_ARGS} -n ${vv_num_proc} \
    /home/share/zhouyongxiao/miniconda3/envs/didavv/bin/python ${vv_script} ${vv_output_path} ${vv_namelist_path} 1234
