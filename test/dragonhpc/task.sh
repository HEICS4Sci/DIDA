#!/bin/bash
# A Dragon-managed task owns the mpirun process and propagates its exit status.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd -P)
mode=$1
role=$2
node=$(hostname -s)
echo "task=$role host=$node pid=$$ allowed=$(awk '/Cpus_allowed_list/ {print $2}' /proc/self/status)"
echo "MPI launcher=$(command -v mpirun) prefix=${OPAL_PREFIX:?site HMPI not loaded}"
export UCX_TLS=sm,tcp,self UCX_NET_DEVICES=enp26s0f0
args=(--mca rmaps_rank_file_physical true -x PATH -x LD_LIBRARY_PATH -x OPAL_PREFIX -x UCX_TLS -x UCX_NET_DEVICES)
if [[ $mode == probe ]]; then
    for sock in /opt/batch/agent/work/container_${CCS_JOB_ID}_*/${CCS_JOB_ID}_drun.socket; do
        if [[ -S $sock ]]; then echo "Donau socket=$sock"; fi
    done
    exec mpirun --bind-to none --map-by ppr:1:node -np 2 -x PATH -x LD_LIBRARY_PATH -x OPAL_PREFIX \
        bash -c 'echo "probe rank=$OMPI_COMM_WORLD_RANK host=$(hostname -s)"; hostname -s > "$PWD/probe.$OMPI_COMM_WORLD_RANK"'
fi
if [[ $role == gtc ]]; then
    exec mpirun --rankfile "$PWD/gtc.ranks" "${args[@]}" -n 32 bash "$here/rank.sh" "$PWD" gtc world
fi
# Each role already owns a single host. A second Donau allocation lookup
# would address the batch socket from a non-batch container.
export OMPI_MCA_ras=^donau OMPI_MCA_plm=isolated
export DRAGON_EXCHANGE=${mode%-ping}
export DIDA_DRAGON_DESCRIPTORS="$PWD/descriptors"
export DIDA_DRAGON_DA_SIZE=16 DIDA_DRAGON_NN_SIZE=16 DIDA_DRAGON_TIMEOUT=180
export DIDA_DRAGON_ROLE=$role
if [[ $mode == *-ping ]]; then
    export DIDA_DRAGON_TIMEOUT=45
    exec mpirun --host "$node:1" --bind-to none -n 1 -x PATH -x LD_LIBRARY_PATH -x OPAL_PREFIX \
        -x DRAGON_ATTACH_TOKEN -x DRAGON_ATTACH_DIR -x DRAGON_EXCHANGE \
        -x DIDA_DRAGON_DESCRIPTORS -x DIDA_DRAGON_TIMEOUT "$PWD/dragon_ping" "$role"
fi
exec mpirun --host "$node:16" --rankfile "$PWD/$node.ranks" "${args[@]}" \
    -x DRAGON_ATTACH_TOKEN -x DRAGON_ATTACH_DIR -x DRAGON_EXCHANGE -x DIDA_DRAGON_DESCRIPTORS \
    -x DIDA_DRAGON_DA_SIZE -x DIDA_DRAGON_NN_SIZE -x DIDA_DRAGON_ROLE -x DIDA_DRAGON_TIMEOUT \
    -n 16 bash "$here/rank.sh" "$PWD" "$mode" "$role"
