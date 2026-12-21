#!/bin/bash
# Run the 100 km two-cycle smoke in one Donau job. Use the existing
# coupled launcher from FE 97744ae with the current native FE build.
set -eo pipefail
: "${CCS_JOB_ID:?submit via dsub}" "${CCS_ALLOC_FILE:?no allocation}"
export DIDA_ROOT=$HOME/DIDA-master
source "$DIDA_ROOT/kp.sourceme"
set -u
here=$(cd "$(dirname "$0")" && pwd -P)
threads=${1:-36}
launch_mode=${2:-coupled}
[[ $launch_mode == coupled || $launch_mode == transport ]]
[[ $threads == 36 || $threads == 24 ]]
grant=$((threads*16+4))
export FE_HOME=$HOME/FE-gtc-clock01/launch
export FE_PYTHON=$HOME/fusionengine-gate-venv/bin/python
export FE_SDK_ROOT=$HOME/FE-gtc-clock01/.runs/fe-sdk
export FE_DIDA_BUILD=$DIDA_ROOT/build-fe-gtc-clock01/build
export FE_NODES=2 FE_CPUS_PER_RANK=$threads FE_DSUB_CPUS=$grant FE_REPLICA_MODE=domain
export FE_POOL_MIB=4096 FE_MODE=coupled FE_TASK_TIMEOUT=600
export FUSIONENGINE_REGISTER_TIMEOUT=240 FUSIONENGINE_RPC_TIMEOUT=120
export DIDA_WRAPPER_SRC=$here/../fe_alltoallv/rank.sh
nl=$here/../namelists/L1/L1-100km-cfengwu-C2-smoke-2c-fe.input
native_nl=${nl%-fe.input}.input
baseline=$HOME/gtc3-exp/run-2626224-two/gtc-r1/letkf_output_nc_to_bin
run=$here/run-$CCS_JOB_ID
mkdir "$run"
cd "$run"
cp "$CCS_ALLOC_FILE" allocation
awk 'NF {print $1}' allocation | sort -u >nodes
cat nodes
[[ $(wc -l <nodes) == 2 ]]
# Under Donau the batch shell may see only the service CPUs. With a
# sufficiently large grant start the coordinator as a compute process through
# the allocation's SSH tree, the same way FE starts the other replica.
primary=$(head -1 nodes)
[[ $primary =~ ^cn[0-9]+$ && $CCS_JOB_ID =~ ^[0-9]+$ ]]
awk -v required="$grant" '$2 < required {exit 1}' allocation
printf '%s\n' "$threads" >threads
echo "batch $(hostname -s) $(grep Cpus_allowed_list /proc/self/status)"
ssh-keyscan -T 5 -t ed25519,rsa "$primary" "$(tail -1 nodes)" > "$run/primary.keys" 2>/dev/null
test -s "$run/primary.keys"
coordinator=(ssh -o BatchMode=yes -o StrictHostKeyChecking=yes -o UserKnownHostsFile="$run/primary.keys" "$primary")
"${coordinator[@]}" 'hostname -s; grep Cpus_allowed_list /proc/self/status; nproc' >coordinator.txt
cat coordinator.txt
[[ $(head -1 coordinator.txt) == "$primary" && $(tail -1 coordinator.txt) -ge $((grant-3)) ]]
sha256sum "$native_nl" "$nl" "$FE_DIDA_BUILD/dida.exe" "$FE_HOME/src/fusionengine/dataexchange/collectives.py" "$here/../fe_alltoallv/rank.sh" "$FE_HOME/examples/dida_lingsheng/app.py" "$FE_SDK_ROOT"/lib/*.a
# Reuse the staging portion of submit_lingsheng, never schedule a nested job.
dsub() { [[ "${!#}" == "$PWD/fe-node-launch.sh" && -x "${!#}" ]]; }
export -f dsub
# A Latin square gives each transport each position exactly once.
arms=(r1/bridge r1/mpi r1/sdk r2/mpi r2/sdk r2/bridge r3/sdk r3/bridge r3/mpi)
all_arms=("${arms[@]}")
# After a failed batch audit, a separately verified first round can be
# followed by rounds 2 and 3 on the same physical placement. Keep both runs.
if [[ -n ${3:-} ]]; then
  prior=$3
  [[ $prior == /* && -s $prior/r1/audit.json ]]
  cmp nodes "$prior/nodes"
  cmp threads "$prior/threads"
  for i in 0 1 2; do
    all_arms[i]=$prior/${arms[i]}
    [[ $(cat "${all_arms[i]}/rc") == 0 && -s ${all_arms[i]}/after.json ]]
  done
  printf '%s\n' "$prior" >prior
  arms=("${arms[@]:3}")
else
  mkdir r1
fi
mkdir r2 r3
audit() {
  # A sampler can still be flushing the final JSON file over the shared FS.
  # Keep hard failures fatal. A completed non-passing audit is never retried.
  local out=$1
  shift
  for attempt in 1 2 3; do
    if "$FE_PYTHON" "$HOME/gtc3-exp/probe.py" check --baseline "$baseline" --out "$out" "$@"; then
      return 0
    fi
    if [[ -e $out ]]; then return 1; fi
    sleep 5
  done
  return 1
}
calibrate() {
  timeout 70 "$FE_PYTHON" "$here/clocks.py" "$run" >"$1" ||
    timeout 70 "$FE_PYTHON" "$here/clocks.py" "$run" >"$1"
}
for trial in "${arms[@]}"; do
  arm=${trial#*/}
  dir=$run/$trial
  echo "$(date -Ins) BEGIN $trial"
  mkdir "$dir"
  cd "$dir"
  if [[ $arm == mpi ]]; then
    cp "$native_nl" namelists.input
    cp "$here"/../submit/{kp.sh,kp-rankfile.sh} .
    cp "$here/mpi-rank.sh" kp-numa-launch.sh
    for f in kp-ai.sh kp-letkf.sh; do cp "$here/mpi-entry.sh" "$f"; done
    chmod +x ./*.sh
    command=(bash ./kp.sh)
  else
    bash "$FE_HOME/examples/dida_lingsheng/submit_lingsheng.sh" "$dir" "$nl" >prepare.log 2>&1 || {
      tail -20 prepare.log; exit 2
    }
    mode=alltoallv
    mirror=0
    if [[ $arm == sdk ]]; then mirror=1; fi
    if [[ $arm == bridge ]]; then mode=gtc3; fi
    {
      printf 'export DIDA_DA_HOST=%q DIDA_NN_HOST=%q\n' "$primary" "$(tail -1 "$run/nodes")"
      printf 'export DIDA_FE_EXCHANGE=%q DIDA_FE_ALGORITHM=gtc3 FE_COMPARE_DIDA_GTC=%q DIDA_FE_GTC3_SYNC=event\n' "$mode" "$mirror"
      printf 'export BENCH_ROOT=%q FE_PYTHON=%q\n' "$HOME/gtc3-exp" "$FE_PYTHON"
      printf 'export PYTHONPATH=%q\n' "$FE_HOME/src:$FE_HOME"
    } >>dida_job.env
    printf 'export FE_APP_ARGS="$FE_APP_ARGS --mpiexec %s/mpiexec.sh"\n' "$here/../fe_alltoallv" >>fe-worker-env.sh
    # Leave headroom for FE control and data services on the shared allocation.
    if (( threads == 24 )); then
      printf 'export FE_APP_ARGS="$FE_APP_ARGS --mem-per-node-gib 128"\n' >>fe-worker-env.sh
    fi
    printf -v launch 'env CCS_JOB_ID=%q CCS_ALLOC_FILE=%q bash %q' \
      "$CCS_JOB_ID" "$run/allocation" "$dir/fe-node-launch.sh"
    command=("${coordinator[@]}" "$launch")
    if [[ $launch_mode == transport ]]; then
      command=("$FE_PYTHON" "$here/transport.py")
    fi
  fi
  mkdir -p evidence ranklogs
  calibrate before.json
  date +%s.%N >begin
  rc=0
  (
    if [[ $arm == mpi ]]; then
      export DIDA_ROOT=$FE_DIDA_BUILD/..
      export atm_ensemble_total=16 ai_use_python=false ai_share_process=false
      export num_proc_ai=16 num_proc_da=16 num_proc=32 ai_model_name=fengwu
      export OMP_NUM_THREADS=$threads ntasks_per_node_da=16 ntasks_per_node_ai=16
      export num_nodes_da=1 num_nodes_ai=1 num_nodes=2
    fi
    "${command[@]}"
  ) >log.out 2>log.err || rc=$?
  date +%s.%N >end
  echo "$rc" >rc
  echo "$(date -Ins) END $trial rc=$rc"
  if (( rc )); then tail -15 log.err; exit "$rc"; fi
  calibrate after.json
  for role in da nn; do
    for ((rank=0;rank<16;rank++)); do
      log=ranklogs/rank_${role}_$rank.log
      [[ $(grep -c '^\[gtc-clock\]' "$log") == 4 ]] || { echo "Incomplete trace $log"; exit 4; }
      if [[ $arm != mpi ]]; then
        grep -q '^\[gtc-op\]' "$log" || { echo "Missing transport trace $log"; exit 4; }
      fi
    done
  done
  if [[ $trial == r1/sdk || $trial == r2/bridge || $trial == r3/mpi ]]; then
    round=${trial%/*}
    cd "$run"
    audit "$round/audit.json" "$round"/{mpi,bridge,sdk}
  fi
done
cd "$run"
audit audit.json "${all_arms[@]}"
