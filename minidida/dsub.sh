#!/bin/bash
#DSUB --mpi hmpi

ulimit -s unlimited
ulimit -c unlimited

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
    echo "mpirun -n $num_proc_da $LETKF_MPI_RUN_ARGS ./minidida.exe $num_proc_da : -n $num_proc_ai  $AI_MPI_RUN_ARGS python ./$py_script $num_proc_da"
    mpirun -n $num_proc_da $LETKF_MPI_RUN_ARGS ./minidida.exe $num_proc_da : -n $num_proc_ai  $AI_MPI_RUN_ARGS python ./$py_script $num_proc_da
    # mpirun -n $num_proc_da ./minidida.exe $num_proc_da : -n $num_proc_ai python ./$py_script $num_proc_da
else
    echo "mpirun -n $num_proc $MPI_RUN_ARGS ./minidida.exe ./namelists.input"
    # mpirun -n $num_proc $MPI_RUN_ARGS ./minidida.exe ./namelists.input
fi

