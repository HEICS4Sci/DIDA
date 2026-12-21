#!/bin/bash
# DIDA native rank wrapper for the 16+16 KP comparison only.
set -euo pipefail
work=$(cd "$(dirname "$0")" && pwd -P)
source "$work/dida_job.env"
source "$work/dida_env.sh"
cd "$work"
export DIDA_FE_ROLE=$1
shift
rank=${OMPI_COMM_WORLD_RANK:-${HMPI_COMM_WORLD_RANK:?}}
export DIDA_LOCAL_RANK=$rank
export KML_BLAS_USE_HBM=0 GFORTRAN_UNBUFFERED_ALL=1
ulimit -s unlimited
mask=$(awk '/^Cpus_allowed_list:/ {print $2}' /proc/$$/status)
cpu=${mask%%[-,]*}
numa_path=(/sys/devices/system/cpu/cpu"$cpu"/node[0-9]*)
numa=${numa_path[0]##*node}
case "$DIDA_FE_ROLE" in
  da) expected=$DIDA_DA_HOST ;;
  nn) expected=$DIDA_NN_HOST ;;
  *) exit 2 ;;
esac
if [[ $(hostname -s) != "$expected" || $numa != "$rank" || $mask != "$((38*rank))-$((38*rank+OMP_NUM_THREADS-1))" ]]; then
  echo "Unexpected placement: $DIDA_FE_ROLE rank=$rank $(hostname -s) expected=$expected numa=$numa mask=$mask" >&2
  exit 2
fi
exe="$DIDA_FE_BUILD/noshared_libraries/numa_$numa/dida.exe"
test -x "$exe"
echo "[wrapper] role=$DIDA_FE_ROLE rank=$rank numa=$numa host=$(hostname -s) mask=$mask"
exec >>"ranklogs/rank_${DIDA_FE_ROLE}_$rank.log" 2>&1
"$FE_PYTHON" "$BENCH_ROOT/probe.py" sample "$DIDA_FE_ROLE" "$rank" "$numa" "$exe" "$mask" \
  "$work/evidence" </dev/null >/dev/null 2>&1 &
exec "$exe" "$@"
