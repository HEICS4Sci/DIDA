#!/bin/bash
# FE launches one independent MPI_COMM_WORLD per node. Restrict each HMPI
# invocation to its already placed local task, with no remote MPI daemon.
set -euo pipefail
if [[ $1 == --version || $1 == -V ]]; then exec mpirun "$@"; fi
[[ $1 == --hostfile && $(wc -l <"$2") == 1 ]]
read -r address slots limit <"$2"
[[ $slots == slots=16 && $limit == max_slots=16 ]]
if [[ " $(hostname -I) " != *" $address "* && "$address" != "$(hostname -s)" ]]; then
  echo "FE hostfile does not identify this compute node: $address on $(hostname -s)" >&2
  exit 2
fi
echo "FE local HMPI $(hostname -s) $address $slots" >&2
# Donau's automatic host selection uses the whole allocation by name,
# whereas this hostfile uses one already verified local address.
exec mpirun --mca plm isolated --mca ras '^donau' "$@"
