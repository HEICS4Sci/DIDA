#!/bin/bash
# Run the 100 km two-cycle smoke in one Donau job. Use the existing
# coupled launcher from FE 97744ae with the current native FE build.
set -eo pipefail
: "${CCS_JOB_ID:?submit via dsub}" "${CCS_ALLOC_FILE:?no allocation}"
export DIDA_ROOT=$HOME/DIDA-master
source "$DIDA_ROOT/kp.sourceme"
set -u
here=$DIDA_ROOT/build-fe-native01/test/fe_alltoallv
export FE_HOME=$HOME/FE-native-01/launch
export FE_PYTHON=$HOME/fusionengine-gate-venv/bin/python
export FE_SDK_ROOT=$HOME/FE-native-01/.runs/fe-sdk
export FE_DIDA_BUILD=$DIDA_ROOT/build-fe-native01/build
export FE_NODES=2 FE_CPUS_PER_RANK=36 FE_DSUB_CPUS=580 FE_REPLICA_MODE=domain
export FE_POOL_MIB=4096 FE_MODE=coupled FE_TASK_TIMEOUT=600
export FUSIONENGINE_REGISTER_TIMEOUT=240 FUSIONENGINE_RPC_TIMEOUT=120
export DIDA_WRAPPER_SRC=$here/rank.sh
nl=$DIDA_ROOT/test/namelists/L1/L1-100km-cfengwu-C2-smoke-2c-fe.input
baseline=$HOME/gtc3-exp/run-2626224-two/gtc-r1/letkf_output_nc_to_bin
run=$here/run-$CCS_JOB_ID
mkdir "$run"
cd "$run"
cp "$CCS_ALLOC_FILE" allocation
awk 'NF {print $1}' allocation | sort -u >nodes
cat nodes
[[ $(wc -l <nodes) == 2 ]]
# Under Donau the batch shell may see only the service CPUs. With a
# whole-node grant start the coordinator as a compute process through
# the allocation's SSH tree, the same way FE starts the other replica.
primary=$(head -1 nodes)
[[ $primary =~ ^cn[0-9]+$ && $CCS_JOB_ID =~ ^[0-9]+$ ]]
awk '$2 < 580 {exit 1}' allocation
echo "batch $(hostname -s) $(grep Cpus_allowed_list /proc/self/status)"
ssh-keyscan -T 5 -t ed25519,rsa "$primary" > "$run/primary.keys" 2>/dev/null
test -s "$run/primary.keys"
coordinator=(ssh -o BatchMode=yes -o StrictHostKeyChecking=yes -o UserKnownHostsFile="$run/primary.keys" "$primary")
"${coordinator[@]}" 'hostname -s; grep Cpus_allowed_list /proc/self/status; nproc' >coordinator.txt
cat coordinator.txt
[[ $(head -1 coordinator.txt) == "$primary" && $(tail -1 coordinator.txt) -ge 577 ]]
sha256sum "$nl" "$FE_DIDA_BUILD/dida.exe" "$FE_HOME/src/fusionengine/dataexchange/collectives.py" "$here/rank.sh" "$FE_HOME/examples/dida_lingsheng/app.py" "$FE_SDK_ROOT"/lib/*.a
# Reuse the staging portion of submit_lingsheng, never schedule a nested job.
dsub() { [[ "${!#}" == "$PWD/fe-node-launch.sh" && -x "${!#}" ]]; }
export -f dsub
arms=(r1/direct r1/gtc3 r1/a2a r2/gtc3 r2/a2a r2/direct r3/a2a r3/direct r3/gtc3)
mkdir r1 r2 r3
for trial in "${arms[@]}"; do
  arm=${trial#*/}
  dir=$run/$trial
  echo "$(date -Ins) BEGIN $trial"
  mkdir "$dir"
  cd "$dir"
  bash "$FE_HOME/examples/dida_lingsheng/submit_lingsheng.sh" "$dir" "$nl" >prepare.log 2>&1 || {
    tail -20 prepare.log; exit 2
  }
  mkdir -p evidence ranklogs
  mode=alltoallv
  if [[ $arm == a2a ]]; then mode=a2a; fi
  {
    printf 'export DIDA_DA_HOST=%q DIDA_NN_HOST=%q\n' "$primary" "$(tail -1 "$run/nodes")"
    printf 'export DIDA_FE_EXCHANGE=%q DIDA_FE_ALGORITHM=%q\n' "$mode" "$arm"
    printf 'export BENCH_ROOT=%q FE_PYTHON=%q\n' "$HOME/gtc3-exp" "$FE_PYTHON"
    printf 'export PYTHONPATH=%q\n' "$FE_HOME/src:$FE_HOME"
  } >>dida_job.env
  printf 'export FE_APP_ARGS="$FE_APP_ARGS --mpiexec %s/mpiexec.sh"\n' "$here" >>fe-worker-env.sh
  date +%s.%N >begin
  rc=0
  printf -v command 'env CCS_JOB_ID=%q CCS_ALLOC_FILE=%q bash %q' \
    "$CCS_JOB_ID" "$run/allocation" "$dir/fe-node-launch.sh"
  "${coordinator[@]}" "$command" >log.out 2>log.err || rc=$?
  date +%s.%N >end
  echo "$rc" >rc
  echo "$(date -Ins) END $trial rc=$rc"
  if (( rc )); then tail -15 log.err; exit "$rc"; fi
done
cd "$run"
"$FE_PYTHON" "$HOME/gtc3-exp/probe.py" check --baseline "$baseline" --out audit.json "${arms[@]}"
for round in r1 r2 r3; do
  "$FE_PYTHON" "$here/check_fields.py" "$run/$round" "$baseline"
done
