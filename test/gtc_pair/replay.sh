#!/bin/bash
set -eo pipefail
: "${CCS_JOB_ID:?submit via dsub}" "${CCS_ALLOC_FILE:?no allocation}"
source "$HOME/DIDA-master/kp.sourceme"
set -u
here=$(cd "$(dirname "$0")" && pwd -P)
root=$HOME/DIDA-master/build-fe-gtc-clock01
sdk=$HOME/FE-gtc-clock01/.runs/fe-sdk
python=$HOME/fusionengine-gate-venv/bin/python
run=$here/run-$CCS_JOB_ID
mkdir "$run"
cd "$run"
cp "$CCS_ALLOC_FILE" allocation
awk 'NF {print $1}' allocation | sort -u >nodes
[[ $(wc -l <nodes) == 2 ]]
da=$(head -1 nodes)
nn=$(tail -1 nodes)
cat nodes
ssh-keyscan -T 5 -t ed25519,rsa "$da" "$nn" >primary.keys 2>/dev/null
test -s primary.keys
driver=replay
if [[ ${1:-} == wire ]]; then
  driver=wire
  shift
  [[ $# -gt 0 ]] || exit 2
fi
mpicxx -O3 -Wall -std=c++14 -fopenmp -I"$root/LIB/GTC/include" -I"$sdk/include" \
  "$here/$driver.cpp" "$root/build/LIB/GTC/libgtc.a" "$sdk/lib/libfusionengine_data.a" \
  -ldl -lpthread -lrt -o replay
sha256sum replay "$root/build/LIB/GTC/libgtc.a" "$sdk/lib/libfusionengine_data.a" | tee hashes
export OMP_NUM_THREADS=1 UCX_TLS=sm,tcp,self UCX_RNDV_THRESH=512K
trials=(r1/bridge r1/mpi r1/sdk r2/mpi r2/sdk r2/bridge r3/sdk r3/bridge r3/mpi)
if [[ $# -gt 0 ]]; then
  trials=()
  for spec in "$@"; do
    [[ $spec =~ ^r[0-9]+-(mpi|[1248]p?)$ ]] || exit 2
    arm=bridge
    if [[ ${spec#*-} == mpi ]]; then arm=mpi; fi
    trials+=("$spec/$arm")
  done
fi
printf '%s\n' "${trials[@]}" >order
for trial in "${trials[@]}"; do
  arm=${trial#*/}
  mkdir -p "$run/$trial"
  mkdir "$run/$trial/ranklogs"
  cd "$run/$trial"
  printf 'export DIDA_DA_HOST=%q DIDA_NN_HOST=%q FE_PYTHON=%q\n' "$da" "$nn" "$python" >dida_job.env
  printf 'export PYTHONPATH=%q OMP_NUM_THREADS=1 OMP_PROC_BIND=false DIDA_FE_GTC3_SYNC=event FE_COMPARE_DIDA_GTC=1\n' \
    "$HOME/FE-gtc-clock01/launch/src" >>dida_job.env
  if [[ $trial == *-*/bridge ]]; then
    param=${trial#*-}
    printf 'export GTC_DIAG=%q\n' "${param%/*}" >>dida_job.env
  fi
  cp "$here/replay-rank.sh" dida_rank_wrapper.sh
  command=("$python" "$here/transport.py")
  if [[ $arm == mpi ]]; then
    bash "$here/../submit/kp-rankfile.sh" "$run/allocation" "$PWD/rankfile" 16 16 16 16 1 1
    command=(mpirun --rankfile "$PWD/rankfile" --mca rmaps_rank_file_physical true
      --mca plm_rsh_agent /usr/bin/ssh --mca plm_rsh_args "-o StrictHostKeyChecking=yes -o UserKnownHostsFile=$run/primary.keys"
      -x PATH -x LD_LIBRARY_PATH -x OMP_NUM_THREADS -x UCX_TLS -x UCX_RNDV_THRESH
      -np 32 bash "$PWD/dida_rank_wrapper.sh" mpi)
  fi
  echo "$(date -Ins) BEGIN $trial"
  timeout 70 "$python" "$here/clocks.py" "$run" >before.json
  date +%s.%N >begin
  rc=0
  "${command[@]}" >log.out 2>log.err || rc=$?
  date +%s.%N >end
  echo "$rc" >rc
  echo "$(date -Ins) END $trial rc=$rc"
  if (( rc )); then tail -12 log.err; exit "$rc"; fi
  timeout 70 "$python" "$here/clocks.py" "$run" >after.json
  if [[ $driver == wire ]]; then
    [[ $(grep -h '^\[wire-ok\]' ranklogs/rank_*.log | wc -l) == 32 ]]
  else
    [[ $(grep -h '^\[checked\]' ranklogs/rank_*.log | wc -l) == 128 ]]
  fi
done
echo REPLAY_OK
