#!/bin/bash
# Each mode runs in its own fresh Donau allocation with one node per role.
set -eo pipefail
umask 077
source "$HOME/DIDA-master/kp.sourceme"
here=$(cd "$(dirname "$0")" && pwd -P)
cd "$here/../../.."
mode=${1:?gtc, ddict, queue, probe, ddict-ping or queue-ping}
case "$mode" in
    probe) cpu=4; mem=8; limit=180 ;;
    ddict-ping|queue-ping)
        cpu=4; mem=8; limit=180
        test -s DIDA/build/COUPLER/libdida_dragon_client.a
        ;;
    gtc|ddict|queue)
        cpu=328; mem=160; limit=600
        test -x DIDA/build/noshared_libraries/numa_15/dida.exe
        ;;
    *) exit 2 ;;
esac
name="dr-$mode-$(date +%m%d-%H%M%S)"
test -x "$HOME/dragonhpc/0.15.0-py311/venv/bin/dragon"
dsub -q q_hpcapp -nn 2 --topology 'rack[count=1]' --mpi hmpi --replica 2 \
    -n "$name" -R "cpu=$cpu;mem=${mem}G" -T "$limit" -oo "$PWD/$name.out" \
    -eo "$PWD/$name.err" bash "$here/run.sh" "$mode" | tee "$name.receipt"
