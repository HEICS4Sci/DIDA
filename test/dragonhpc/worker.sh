#!/bin/bash
set -euo pipefail
umask 077
cd "$1"
shift
node=$(hostname -s)
grep -Fxq "$node" nodes
rank=${OMPI_COMM_WORLD_RANK:?}
# HMPI only distributes the helpers. The Dragon processes do not join MPI.
for key in ${!OMPI_@} ${!PMIX_@} ${!PMI_@} ${!OPAL_@}; do unset "$key"; done
case "${1##*/}" in
    dragon-network-config-launch-helper)
        exec "$@" > "network.$node.json" 2> "network.$node.err" ;;
    dragon-backend)
        printf 'backend=%s hmpi_rank=%s allowed_cpus=%s\n' "$node" "$rank" \
            "$(awk '/Cpus_allowed_list/ {print $2}' /proc/self/status)" > "backend.$node.txt"
        exec "$@" > "backend.$node.out" 2> "backend.$node.err" ;;
    *) exit 2 ;;
esac
