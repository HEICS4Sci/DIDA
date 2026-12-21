#!/bin/bash
# Match the FE placement and check the actual CPU mask before MPI starts.
set -euo pipefail
work=$PWD
gid=${OMPI_COMM_WORLD_RANK:-${HMPI_COMM_WORLD_RANK:?}}
rank=$((gid%16))
role=da
if (( gid >= 16 )); then role=nn; fi
DIDA_DA_HOST=$(head -1 ../../nodes)
DIDA_NN_HOST=$(tail -1 ../../nodes)
FE_PYTHON=$HOME/fusionengine-gate-venv/bin/python
BENCH_ROOT=$HOME/gtc3-exp
export KML_BLAS_USE_HBM=0 GFORTRAN_UNBUFFERED_ALL=1
ulimit -s unlimited
mask=$(awk '/^Cpus_allowed_list:/ {print $2}' /proc/$$/status)
cpu=${mask%%[-,]*}
numa_path=(/sys/devices/system/cpu/cpu"$cpu"/node[0-9]*)
numa=${numa_path[0]##*node}
case "$role" in
  da) expected=$DIDA_DA_HOST ;;
  nn) expected=$DIDA_NN_HOST ;;
  *) exit 2 ;;
esac
if [[ $(hostname -s) != "$expected" || $numa != "$rank" || $mask != "$((38*rank))-$((38*rank+OMP_NUM_THREADS-1))" ]]; then
  echo "Unexpected placement: $role rank=$rank $(hostname -s) expected=$expected numa=$numa mask=$mask" >&2
  exit 2
fi
exe="$DIDA_ROOT/build/noshared_libraries/numa_$numa/dida.exe"
test -x "$exe"
echo "[wrapper] role=$role rank=$rank numa=$numa host=$(hostname -s) mask=$mask"
exec >>"ranklogs/rank_${role}_$rank.log" 2>&1
"$FE_PYTHON" "$BENCH_ROOT/probe.py" sample "$role" "$rank" "$numa" "$exe" "$mask" \
  "$work/evidence" </dev/null >/dev/null 2>&1 &
exec "$exe" "$@"
