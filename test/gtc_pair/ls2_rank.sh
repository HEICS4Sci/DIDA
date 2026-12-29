#!/bin/bash
# Common wrapper for a joint 32-rank world and two separate 16-rank worlds.
set -euo pipefail
cd "$(dirname "$0")"
source ./dida_job.env
source ./dida_env.sh
gid=${OMPI_COMM_WORLD_RANK:-${HMPI_COMM_WORLD_RANK:?}}
case $1 in
  da|nn) role=$1; shift; rank=$gid; export DIDA_FE_ROLE=$role DIDA_LOCAL_RANK=$rank ;;
  *) role=da; if ((gid >= 16)); then role=nn; fi; rank=$((gid%16)); unset DIDA_FE_ROLE ;;
esac
export KML_BLAS_USE_HBM=0 GFORTRAN_UNBUFFERED_ALL=1
ulimit -s unlimited
host=$(hostname -s)
mask=$(awk '/^Cpus_allowed_list:/ {print $2}' /proc/$$/status)
cpu=${mask%%[-,]*}
paths=(/sys/devices/system/cpu/cpu"$cpu"/node[0-9]*)
numa=${paths[0]##*node}
expected=$DIDA_DA_HOST
[[ $role == da ]] || expected=$DIDA_NN_HOST
echo "role=$role rank=$rank host=$host expected=$expected mask=$mask numa=$numa"
[[ $host == "$expected" && $numa == "$rank" && $mask == "$((rank*38))-$((rank*38+OMP_NUM_THREADS-1))" ]] || exit 88
exe=$DIDA_ROOT/build/noshared_libraries/numa_$numa/dida.exe
test -x "$exe"
if [[ ${GTC_VERIFY_ACTIVE:-0} == 1 ]]; then
  [[ $OMP_WAIT_POLICY == active && $OMP_NUM_THREADS == 20 && $OMP_PROC_BIND == close && $OMP_PLACES == cores ]] || exit 89
  exe=$(readlink -f "$exe")
fi
exec >>"ranklogs/rank_${role}_$rank.log" 2>&1
echo "role=$role rank=$rank host=$host mask=$mask replica=$numa exe=$exe"
"$FE_PYTHON" -B "$BENCH_ROOT/ls2_probe.py" "$$" "$role" "$rank" "$exe" \
 </dev/null >"evidence/$role-$rank.probe.log" 2>&1 &
exec "$exe" "$@"
