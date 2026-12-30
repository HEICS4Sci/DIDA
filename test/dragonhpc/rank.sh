#!/bin/bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd -P)
cd "$1"
role=$3
gid=${OMPI_COMM_WORLD_RANK:?}
if [[ $role == world ]]; then
    [[ $OMPI_COMM_WORLD_SIZE == 32 ]]
    if (( gid < 16 )); then role=da; else role=nn; fi
elif [[ $2 == fe ]]; then
    [[ $OMPI_COMM_WORLD_SIZE == 16 && $DIDA_FE_ROLE == "$role" ]]
else
    [[ $OMPI_COMM_WORLD_SIZE == 16 && $DIDA_DRAGON_ROLE == "$role" && $DRAGON_EXCHANGE == "$2" ]]
fi
rank=$((gid%16))
exec >"ranklogs/rank_${role}_$rank.log" 2>&1
mapfile -t hosts < nodes
expected=${hosts[0]}
if [[ $role == nn ]]; then expected=${hosts[1]}; fi
node=$(hostname -s)
mask=$(awk '/Cpus_allowed_list/ {print $2}' /proc/$$/status)
cpu=$((rank*38))
numas=(/sys/devices/system/cpu/cpu"$cpu"/node[0-9]*)
numa=${numas[0]##*node}
echo "role=$role rank=$rank host=$node expected=$expected mask=$mask numa=$numa size=$OMPI_COMM_WORLD_SIZE"
[[ $node == "$expected" && $numa == "$rank" && $mask == "$cpu-$((cpu+19))" ]] || exit 88
ulimit -s unlimited
ulimit -c 0
export OMP_NUM_THREADS=20 OMP_PROC_BIND=close OMP_PLACES=cores OMP_MAX_ACTIVE_LEVELS=1
export OMP_DYNAMIC=false OMP_SCHEDULE=static OMP_WAIT_POLICY=active OMP_DISPLAY_AFFINITY=FALSE
export KML_BLAS_USE_HBM=0 GFORTRAN_UNBUFFERED_ALL=1 MY_MEMPOOL_LOG_LEVEL=error
export FENGWU_HBM_SIZE_GB=1.0 FENGWU_MEM_SIZE_GB=3 FENGWU_HBM_PAGE_SIZE=2m
export DIDA_HBMPOOL_4K=2.2 DIDA_HBMPOOL_2M=0.0 DIDA_DDRPOOL_4K=1.0 DIDA_DDRPOOL_2M=0.0
export DIDA_EVD_USE_HBM=4k DIDA_EVD_BACKEND=chevd CHEVD_TOL=10 DIDA_FUXI_PREC=bf16 DIDA_TEST_MXN=0
export GTC_MSTAGE_DIDA_98=3stage+fastsetup+ondemandbuffer+color:10000+window:8
export GTC_MSTAGE_DIDA_99=$GTC_MSTAGE_DIDA_98
export UCX_WARN_UNUSED_ENV_VARS=n UCX_RNDV_THRESH=512K BINDPROCNIC_NOSHOW=1
export OMPI_MCA_grpcomm_direct_priority=100 OMPI_MCA_coll_tuned_use_dynamic_rules=true
export OMPI_MCA_coll_tuned_alltoallv_algorithm=1
if [[ -f paired-arm ]]; then
    unset DIDA_P2P_SWEEP DIDA_DRAGON_LOCAL_WRITE DIDA_DRAGON_QUEUE_FLUSH
    case $(<paired-arm) in
        L) export DIDA_DRAGON_LOCAL_WRITE=1 ;;
        B) export DIDA_DRAGON_QUEUE_FLUSH=0 ;;
    esac
    if [[ -s sweep-order ]]; then
        DIDA_P2P_SWEEP=$(<sweep-order)
        [[ $DIDA_P2P_SWEEP == up || $DIDA_P2P_SWEEP == down ]]
        export DIDA_P2P_SWEEP
    fi
    export DIDA_PAIR_TIMING=1 UCX_NET_DEVICES=enp26s0f0 UCX_TLS=sm,tcp,self
    echo "paired-exec=$root/build/noshared_libraries/numa_$numa/dida.exe omp=$OMP_NUM_THREADS wait=$OMP_WAIT_POLICY"
fi
exec "$root/build/noshared_libraries/numa_$numa/dida.exe" "$PWD/namelists.input"
