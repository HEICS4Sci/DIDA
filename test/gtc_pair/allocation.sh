#!/bin/bash
# Observe only scheduler-provided CPU sets in a short two-host allocation.
set -eo pipefail
: "${CCS_JOB_ID:?}" "${CCS_ALLOC_FILE:?}"
source "$HOME/DIDA-master/kp.sourceme"
dir=$(cd "$(dirname "$0")" && pwd)/probe-$CCS_JOB_ID
mkdir "$dir"
cd "$dir"
cp "$CCS_ALLOC_FILE" allocation
awk 'NF {print $1}' allocation | sort -u >nodes
[[ $(wc -l <nodes) -eq 2 ]]
echo "BATCH $(hostname -s) $(grep Cpus_allowed_list /proc/self/status)"
awk '{print $1,$2}' allocation
ssh-keyscan -T 5 -t ed25519,rsa -f nodes >hostkeys 2>/dev/null
while read -r host; do
  ssh -n -o BatchMode=yes -o StrictHostKeyChecking=yes -o UserKnownHostsFile="$PWD/hostkeys" "$host" \
    'hostname -s; nproc; grep Cpus_allowed_list /proc/self/status; grep cpuset /proc/self/cgroup'
done <nodes
mpirun --bind-to none --map-by ppr:1:node -np 2 /bin/bash -c \
  'echo "HMPI $(hostname -s) $(nproc) $(grep Cpus_allowed_list /proc/self/status)"'
