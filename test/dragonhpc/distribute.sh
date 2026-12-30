#!/bin/bash
# Dragon calls this once for network discovery and once for its backends.
set -euo pipefail
: "${CCS_JOB_ID:?}" "${CCS_ALLOC_FILE:?}"
[[ $1 == 2 ]]
shift
root=$(cd "$(dirname "$0")" && pwd -P)
exports=(-x PATH -x LD_LIBRARY_PATH -x VIRTUAL_ENV -x PYTHONNOUSERSITE
         -x DIDA_SITE_MCA -x CCS_ALLOC_FILE -x CCS_JOB_ID -x PYTHONUNBUFFERED -x OMP_NUM_THREADS -x OPENBLAS_NUM_THREADS)
for key in ${!DRAGON_@}; do exports+=(-x "$key"); done
launch=(mpirun --bind-to none --map-by ppr:1:node -np 2 "${exports[@]}"
        bash "$root/worker.sh" "$PWD")
case "${1##*/}" in
    dragon-network-config-launch-helper)
        "${launch[@]}" "$@" 2> network.err
        # Emit intact descriptors, tagged in the order of the allocation.
        rank=0
        while read -r node; do
            test -s "network.$node.json"
            printf '%d: %s\n' "$rank" "$(cat "network.$node.json")"
            rank=$((rank+1))
        done < nodes
        ;;
    dragon-backend) exec "${launch[@]}" "$@" ;;
    *) echo "Unexpected Dragon helper: $1" >&2; exit 2 ;;
esac
