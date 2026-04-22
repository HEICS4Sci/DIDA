#!/bin/bash
# NUMA 副本启动器: RANK_NUMA 由调用方（kp-letkf/kp-ai）计算并 export
# echo "[INFO] rank=${OMPI_COMM_WORLD_RANK:-NA} numa=${RANK_NUMA:-NA} exe=${DIDA_ROOT}/build/numa_${RANK_NUMA}/dida.exe"
# exec "${DIDA_ROOT}/build/noshared_libraries/numa_${RANK_NUMA}/dida.exe" "$@"
# exec numactl -P "$((RANK_NUMA + 16))" "${DIDA_ROOT}/build/noshared_libraries/numa_${RANK_NUMA}/dida.exe" "$@"
exec "${DIDA_ROOT}/build/noshared_libraries/numa_${RANK_NUMA}/dida.exe" "$@"
