#!/bin/bash
# One allocation, identical role placement, executable and input data.
set -eo pipefail
umask 077
: "${CCS_JOB_ID:?submit via dsub}" "${CCS_ALLOC_FILE:?missing allocation}"
base=$(cd "$(dirname "$0")/../../.." && pwd -P)
here=$base/DIDA/test/gtc_pair
source "$HOME/DIDA-master/kp.sourceme"
set -u
shared_pair=0
previous=
if [[ ${1:-} == --shared-pair ]]; then
  shared_pair=1
  [[ $# == 4 ]] || { echo 'usage: ls2_pair.sh --shared-pair 1|2|reverse|finish-JOB DA_HOST NN_HOST' >&2; exit 2; }
  da_host=$3
  nn_host=$4
  case $2 in
    1) set -- a-dedicated a-shared ;;
    2) set -- a-dedicated a-shared b-shared b-dedicated ;;
    reverse) set -- b-shared b-dedicated ;;
    finish-*)
      [[ $2 =~ ^finish-([0-9]+)$ ]] || exit 2
      previous=$base/run-${BASH_REMATCH[1]}
      set -- b-dedicated
      ;;
    *) exit 2 ;;
  esac
  # Both arms use the same allocation, including four CPUs for the dedicated arm.
  : "${FE_DSUB_CPUS:=328}"
  (( FE_DSUB_CPUS >= 325 )) || exit 2
fi
export DIDA_ROOT=$base/DIDA FE_HOME=$base/FusionEngine
export FE_PYTHON=$HOME/fusionengine-gate-venv/bin/python
export FE_SDK_ROOT=$FE_HOME/.runs/fe-sdk FE_DIDA_BUILD=$DIDA_ROOT/build
export FE_NODES=2 FE_CPUS_PER_RANK=20 FE_DSUB_CPUS=${FE_DSUB_CPUS:-324} FE_REPLICA_MODE=domain
export FE_POOL_MIB=4096 FE_TASK_TIMEOUT=1200 FUSIONENGINE_REGISTER_TIMEOUT=240 FUSIONENGINE_RPC_TIMEOUT=120
export DIDA_WRAPPER_SRC=$here/ls2_rank.sh
cd "$base"
sha256sum --quiet -c compiled.sha256
run=$base/run-$CCS_JOB_ID
mkdir "$run"
cd "$run"
cp "$CCS_ALLOC_FILE" allocation
awk 'NF {print $1}' allocation | sort -u >nodes
cat nodes
[[ $(wc -l <nodes) == 2 ]]
primary=$(head -1 nodes)
peer=$(tail -1 nodes)
[[ $primary =~ ^cn[0-9]+$ && $peer =~ ^cn[0-9]+$ && $CCS_JOB_ID =~ ^[0-9]+$ ]]
awk -v required="$FE_DSUB_CPUS" '$2 < required {exit 1}' allocation
if (( shared_pair )); then
  [[ $primary == "$da_host" && $peer == "$nn_host" ]] || {
    echo "Expected DA=$da_host NN=$nn_host, allocation sorted to $primary $peer" >&2
    exit 3
  }
  printf '%s\n' "$@" >order
  cp "$base/compiled.sha256" .
  sha256sum "$here"/ls2_{pair.sh,launch.sh,rank.sh,owner.py,probe.py,clocks.py,shared.py} \
    "$FE_HOME/examples/dida_lingsheng/"{app.py,dida_env.sh} \
    "$DIDA_ROOT/test/namelists/L1/L1-100km-cfengwu-C2-smoke-4c-fe.input" >inputs.sha256
  if [[ -n $previous ]]; then
    # A timed-out allocation may have finished the first arm of the reverse pair.
    # Preserve both job IDs. Only this driver may differ between allocations.
    cmp nodes "$previous/nodes"
    cmp compiled.sha256 "$previous/compiled.sha256"
    cmp <(tail -n +2 inputs.sha256) <(tail -n +2 "$previous/inputs.sha256")
    test -s "$previous/b-shared/verification.json"
    [[ $(<"$previous/b-shared/rc") == 0 && ! -s $previous/b-dedicated/verification.json ]]
    printf '%s\n' "${previous##*/}" >predecessor
  fi
fi
# Use HMPI's site-configured remote startup for one process per host.
replicas=(mpirun --bind-to none --map-by ppr:1:node -np 2 -x PATH -x LD_LIBRARY_PATH)
# Only stage the worker environments. Reuse the existing Donau allocation.
dsub() { [[ "${!#}" == "$PWD/fe-node-launch.sh" && -x "${!#}" ]]; }
export -f dsub
calibrate() {
  local -a transport=()
  if (( shared_pair )); then
    # The default inter-node MPI path may stall after MPI_Init. Scope TCP
    # selection to the clock probe, keeping both application worlds unchanged.
    transport=(--mca pml ob1 --mca btl self,vader,tcp --mca btl_tcp_if_include enp26s0f0)
  fi
  timeout -k 5 90 "${replicas[@]}" "${transport[@]}" "$FE_PYTHON" -B "$here/ls2_clocks.py" "$1" "$shared_pair"
}
if (( $# == 0 )); then set -- stock mpi bridge; fi
for arm in "$@"; do
  dir=$run/$arm
  export FE_MODE=coupled
  suffix=-fe
  mode=alltoallv
  case "$arm" in
    stock) ;;
    bridge) mode=gtc3 ;;
    bridge-[1248]) mode=gtc3 ;;
    [ab]-dedicated|[ab]-shared) (( shared_pair )); mode=gtc3 ;;
    mpi) FE_MODE=mpmd; suffix= ;;
    *) exit 2 ;;
  esac
  echo "$(date -Ins) BEGIN $arm"
  mkdir "$dir"
  cd "$dir"
  nl=$DIDA_ROOT/test/namelists/L1/L1-100km-cfengwu-C2-smoke-4c$suffix.input
  bash "$FE_HOME/examples/dida_lingsheng/submit_lingsheng.sh" "$dir" "$nl" >prepare.log 2>&1 || {
    tail -20 prepare.log; exit 2
  }
  mkdir evidence ranklogs
  {
    printf 'export DIDA_DA_HOST=%q DIDA_NN_HOST=%q BENCH_ROOT=%q FE_PYTHON=%q\n' "$primary" "$peer" "$here" "$FE_PYTHON"
    printf 'export DIDA_FE_EXCHANGE=%q DIDA_FE_ALGORITHM=gtc3 FE_COMPARE_DIDA_GTC=0 DIDA_FE_GTC3_SYNC=event\n' "$mode"
    printf 'export PYTHONPATH=%q\n' "$FE_HOME/src:$FE_HOME"
  } >>dida_job.env
  printf 'export FE_APP_ARGS="$FE_APP_ARGS --mpiexec %s/../fe_alltoallv/mpiexec.sh --mem-per-node-gib 128"\n' "$here" >>fe-worker-env.sh
  if [[ $arm == bridge-* ]]; then
    printf 'export FE_APP_ARGS="$FE_APP_ARGS --shm-cpus-per-node %s"\n' "${arm#bridge-}" >>fe-worker-env.sh
  elif (( shared_pair )); then
    echo 'export GTC_VERIFY_ACTIVE=1' >>dida_job.env
    if [[ $arm == *-dedicated ]]; then
      echo 'export FE_APP_ARGS="$FE_APP_ARGS --shm-cpus-per-node 4"' >>fe-worker-env.sh
    else
      echo 'export FE_APP_ARGS="$FE_APP_ARGS --shm-shared-cpu-ids 586,587,588,589"' >>fe-worker-env.sh
    fi
  fi
  offset=0
  for host in "$primary" "$peer"; do
    echo "$host slots=16" >>gtc.hosts
    for j in {0..15}; do
      echo "rank $((offset+j))=$host slot=$((38*j))-$((38*j+FE_CPUS_PER_RANK-1))" >>gtc.ranks
    done
    offset=16
  done
  calibrate before.json
  if [[ $arm == mpi ]]; then
    command=(bash "$here/ls2_launch.sh" "$dir" "$arm")
  else
    command=("${replicas[@]}" bash "$here/ls2_launch.sh" "$dir" "$arm" "$CCS_JOB_ID")
  fi
  date +%s.%N >begin
  rc=0
  "${command[@]}" >log.out 2>log.err || rc=$?
  date +%s.%N >end
  echo "$rc" >rc
  echo "$(date -Ins) END $arm rc=$rc"
  if (( rc )); then exit "$rc"; fi
  calibrate after.json
  find letkf_output_nc_to_bin -type f -name 'rank_*.bin' | sort | xargs -r sha256sum >fields.sha256
  wc -l fields.sha256
  if (( shared_pair )); then
    "$FE_PYTHON" -B "$here/ls2_shared.py"
    if [[ -n $previous ]]; then
      cmp fields.sha256 "$previous/b-shared/fields.sha256"
    elif [[ $arm != "${1}" ]]; then
      cmp fields.sha256 "../$1/fields.sha256"
    fi
  fi
done
if (( shared_pair )); then
  cd "$run"
  # Include only the measurements, with no deployment environment or session credentials.
  archive=(nodes order compiled.sha256 inputs.sha256 workers-*.jsonl)
  if [[ -n $previous ]]; then archive+=(predecessor); fi
  for arm in "$@"; do
    archive+=("$arm"/{begin,end,rc,before.json,after.json,measured.json,verification.json,grants.log,fields.sha256})
    archive+=("$arm"/{dida.summary,dida-nn.summary,evidence,ranklogs})
  done
  tar czf "$base/share-$CCS_JOB_ID.tar.gz" "${archive[@]}"
  sha256sum "$base/share-$CCS_JOB_ID.tar.gz"
fi
echo PAIR_DONE
