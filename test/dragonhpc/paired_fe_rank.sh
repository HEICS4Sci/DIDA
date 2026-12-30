#!/bin/bash
# This file is staged as dida_rank_wrapper.sh by the existing FE example.
set -eo pipefail
cd "$(dirname "$0")"
source ./dida_job.env
source ./dida_env.sh
set -u
case "$1" in
    da|nn) export DIDA_FE_ROLE="$1" DIDA_FE_EXCHANGE=a2a
           role=$1; mode=fe; shift ;;
    *)     role=world; mode=gtc ;;
esac
[[ "$1" == "$PWD/namelists.input" && $OMP_NUM_THREADS == 20 ]]
exec bash "$DIDA_ROOT/test/dragonhpc/rank.sh" "$PWD" "$mode" "$role"
