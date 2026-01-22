#!/bin/bash
#DSUB --mpi hmpi

# source /work_ssd/software/HPCKit/latest/setvars.sh --use-bisheng --force
#echo `/usr/bin/env`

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

ulimit -s unlimited
ulimit -c unlimited
    
RANK=0
RFPATH=${CCS_JOB_ID}-rankfile
for NODE in `awk '{print $1}'  ${CCS_ALLOC_FILE} | sort  ` 
do
    for NUMA in {0..15}
    do
        echo rank $RANK=$NODE slot=$(($NUMA * 38))-$((NUMA * 38 + 37))
        RANK=$(($RANK + 1))
    done
done >  ${RFPATH}

LETKF_RFPATH=${CCS_JOB_ID}-letkf-rankfile
AI_RFPATH=${CCS_JOB_ID}-ai-rankfile

awk -v n=${num_proc_da} '
NR <= n { print > "'"${LETKF_RFPATH}"'" }
NR >  n { print > "'"${AI_RFPATH}"'" }
' ${RFPATH}

# MPI_RUN_ARGS="--mca rmaps_rank_file_physical true \
# MPI_RUN_ARGS="--rankfile $RFPATH  \
# LETKF_MPI_RUN_ARGS="--rankfile $LETKF_RFPATH  \
# LETKF_MPI_RUN_ARGS="--rankfile $LETKF_RFPATH  \
# LETKF_MPI_RUN_ARGS="--rankfile $RFPATH  \
LETKF_MPI_RUN_ARGS="\
    --mca rmaps_rank_file_physical true \
    --mca grpcomm_direct_priority 100 \
    --mca coll_tuned_use_dynamic_rules true \
    --mca coll_tuned_alltoallv_algorithm 1\
    --mca plm_rsh_agent /usr/bin/ssh \
    -x PATH \
    -x LD_LIBRARY_PATH \
    -x UCX_TLS=rc \
    -x UCX_RC_VERBS_ROCE_LOCAL_SUBNET=y \
    -x UCX_UD_VERBS_ROCE_LOCAL_SUBNET=y \
    -x UCX_RNDV_THRESH=512K \
    -x BINDPROCNIC_NOSHOW=1"

# AI_MPI_RUN_ARGS="--rankfile $AI_RFPATH  \
# AI_MPI_RUN_ARGS="--rankfile $RFPATH  \
    # --mca grpcomm_direct_priority 100 \
AI_MPI_RUN_ARGS="--mca grpcomm_direct_priority 100 \
    --mca rmaps_rank_file_physical true \
    --mca coll_tuned_use_dynamic_rules true \
    --mca coll_tuned_alltoallv_algorithm 1\
    --mca plm_rsh_agent /usr/bin/ssh \
    -x PATH \
    -x LD_LIBRARY_PATH \
    -x UCX_TLS=rc \
    -x UCX_RC_VERBS_ROCE_LOCAL_SUBNET=y \
    -x UCX_UD_VERBS_ROCE_LOCAL_SUBNET=y \
    -x UCX_RNDV_THRESH=512K \
    -x BINDPROCNIC_NOSHOW=1"

if [[ "$ai_use_python" == "true" ]]; then
    echo "mpirun -n $num_proc_da $LETKF_MPI_RUN_ARGS ./dida.exe ./namelists.input : -n $num_proc_ai  $AI_MPI_RUN_ARGS /home/share/zhouyongxiao/miniconda3/envs/py310/bin/python ./$py_script $num_proc_da"
    mpirun -n $num_proc_da $LETKF_MPI_RUN_ARGS ./dida.exe ./namelists.input : -n $num_proc_ai  $AI_MPI_RUN_ARGS /home/share/zhouyongxiao/miniconda3/envs/py310/bin/python ./$py_script $num_proc_da
else
    echo "mpirun -n $num_proc $MPI_RUN_ARGS ./dida.exe ./namelists.input"
    mpirun -n $num_proc $MPI_RUN_ARGS ./dida.exe ./namelists.input
fi

