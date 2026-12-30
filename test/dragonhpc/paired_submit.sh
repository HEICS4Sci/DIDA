#!/bin/bash
# Two orders balance startup position for both the GTC and point-to-point pairs.
set -eo pipefail
umask 077
source "$HOME/DIDA-master/kp.sourceme"
here=$(cd "$(dirname "$0")" && pwd -P)
cd "$here/../../.."
test -s DIDA/paired.sha256
test -x DIDA/build/noshared_libraries/numa_15/dida.exe
extra=()
if [[ ${1:-} == --sweep ]]; then
    extra=(--sweep)
    shift
    if [[ $# == 0 ]]; then set -- LBEQD DQEBL; fi
    : "${PAIR_LIMIT:=3650}"
    pattern='^[LBEQD]+$'
else
    if [[ $# == 0 ]]; then set -- CGDEQ GCQED; fi
    pattern='^[CGEQD]+$'
fi
for seq in "$@"; do
    [[ $seq =~ $pattern ]]
    for arm in C G E Q D L B; do
        [[ $seq != *"$arm"*"$arm"* ]]
    done
done
name=dr-fe-$(date +%m%d-%H%M%S)
dsub -q q_hpcapp -nn 2 --topology 'rack[count=1]' --mpi hmpi --replica 2 \
    -n "$name" -R 'cpu=328;mem=160G' -T "${PAIR_LIMIT:-2900}" \
    -oo "$PWD/$name.out" -eo "$PWD/$name.err" bash "$here/paired.sh" "${extra[@]}" "$@" | tee "$name.receipt"
