#!/bin/bash
# One allocation, identical role placement, executable and input data.
set -eo pipefail
umask 077
: "${CCS_JOB_ID:?submit via dsub}" "${CCS_ALLOC_FILE:?missing allocation}"
base=$(cd "$(dirname "$0")/../../.." && pwd -P)
here=$base/DIDA/test/gtc_pair
source "$HOME/DIDA-master/kp.sourceme"
set -u
export DIDA_ROOT=$base/DIDA FE_HOME=$base/FusionEngine
export FE_PYTHON=$HOME/fusionengine-gate-venv/bin/python
export FE_SDK_ROOT=$FE_HOME/.runs/fe-sdk FE_DIDA_BUILD=$DIDA_ROOT/build
export FE_NODES=2 FE_CPUS_PER_RANK=20 FE_DSUB_CPUS=324 FE_REPLICA_MODE=domain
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
ssh-keyscan -T 5 -t ed25519,rsa "$primary" "$peer" > "$run/primary.keys" 2>/dev/null || true
test -s "$run/primary.keys"
coordinator=(ssh -o BatchMode=yes -o StrictHostKeyChecking=yes -o UserKnownHostsFile="$run/primary.keys" "$primary")
"${coordinator[@]}" 'hostname -s; grep Cpus_allowed_list /proc/self/status; nproc' >coordinator.txt
cat coordinator.txt
[[ $(head -1 coordinator.txt) == "$primary" && $(tail -1 coordinator.txt) -ge $((FE_DSUB_CPUS-3)) ]]
# Only stage the worker environments. Reuse the existing Donau allocation.
dsub() { [[ "${!#}" == "$PWD/fe-node-launch.sh" && -x "${!#}" ]]; }
export -f dsub
calibrate() {
  timeout 70 "$FE_PYTHON" "$here/clocks.py" "$run" >"$1" ||
    timeout 70 "$FE_PYTHON" "$here/clocks.py" "$run" >"$1"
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
  offset=0
  for host in "$primary" "$peer"; do
    echo "$host slots=16" >>gtc.hosts
    for j in {0..15}; do
      echo "rank $((offset+j))=$host slot=$((38*j))-$((38*j+FE_CPUS_PER_RANK-1))" >>gtc.ranks
    done
    offset=16
  done
  calibrate before.json
  printf -v cmd 'env CCS_JOB_ID=%q CCS_ALLOC_FILE=%q bash %q %q %q' "$CCS_JOB_ID" "$run/allocation" "$here/ls2_launch.sh" "$dir" "$arm"
  date +%s.%N >begin
  rc=0
  "${coordinator[@]}" "$cmd" >log.out 2>log.err || rc=$?
  date +%s.%N >end
  echo "$rc" >rc
  echo "$(date -Ins) END $arm rc=$rc"
  if (( rc )); then exit "$rc"; fi
  calibrate after.json
  find letkf_output_nc_to_bin -type f -name 'rank_*.bin' | sort | xargs -r sha256sum >fields.sha256
  wc -l fields.sha256
done
echo PAIR_DONE
