#!/bin/bash
# Run each arm once per round inside a single Donau allocation.
set -eo pipefail
umask 077
: "${CCS_JOB_ID:?}" "${CCS_ALLOC_FILE:?}"
here=$(cd "$(dirname "$0")" && pwd -P)
root=$(cd "$here/../.." && pwd -P)
source "$HOME/DIDA-master/kp.sourceme"
base=$HOME/DIDA-master/pr6-numa-1229a
tools=$base/p3site2
dragon=$HOME/dragonhpc/0.15.0-py311
ref=$HOME/DIDA-master/gtc-ls2-1228a/run-2786413/mpi
nml=$root/test/namelists/L1/L1-100km-cfengwu-C2-smoke-4c
run=$(dirname "$root")/run-$CCS_JOB_ID
mkdir "$run"
cd "$run"
trap 'code=$?; echo "$code" > "$run/exit-code"; echo "PAIRED_EXIT=$code $(date -Is)"' EXIT
cp "$CCS_ALLOC_FILE" allocation
awk 'NF && $2<328 {exit 1}' allocation
awk 'NF {print $1}' allocation | sort -u > nodes
mapfile -t hosts <nodes
[[ ${#hosts[@]} == 2 ]]
batch=$(hostname -s)
[[ $batch == "${hosts[0]}" ]] || { echo "batch is not DA host"; exit 3; }
cat allocation
(cd "$root" && sha256sum --quiet -c paired.sha256)
(cd "$base" && sha256sum --quiet -c products.sha256)
(cd "$tools" && sha256sum --quiet -c run.sha256)
cmp "$nml.input" "$ref/namelists.input"
cp "$root"/paired.sha256 "$base"/{revision-fe.txt,products.sha256} .
export BENCH_SITE_PLM=${OMPI_MCA_plm:-} BENCH_SITE_AGENT=${OMPI_MCA_plm_rsh_agent:-}
replicas=(mpirun --bind-to none --map-by ppr:1:node -np 2 -x PATH -x LD_LIBRARY_PATH
          -x BENCH_SITE_PLM -x BENCH_SITE_AGENT)
timeout 60 "${replicas[@]}" bash -c 'cd "$1"; n=$(hostname -s); hostname -I > "$n.ips"; grep Cpus_allowed_list /proc/self/status > "$n.cpu"' bash "$run"
for host in "${hosts[@]}"; do test -s "$host.ips"; cat "$host.cpu"; done
set -u
sweep=0
if [[ ${1:-} == --sweep ]]; then
    sweep=1
    shift
fi

prepare_fe() {
    export DIDA_ROOT="$root" FE_HOME="$base/FusionEngine" FE_DIDA_BUILD="$root/build"
    export FE_PYTHON="$HOME/fusionengine-gate-venv/bin/python" FE_SDK_ROOT="$base/.runs/fe-sdk"
    export FE_NODES=2 FE_CPUS_PER_RANK=20 FE_DSUB_CPUS=328 FE_REPLICA_MODE=domain
    export FE_TASK_TIMEOUT=720 FE_SHM_CPUS_PER_NODE=4 FUSIONENGINE_RPC_TIMEOUT=120
    export FE_POOL_MIB=4096 DIDA_WRAPPER_SRC="$here/paired_fe_rank.sh"
    unset _FE_SHM_REUSE _FE_SHM_CONTINUOUS FUSIONENGINE_SHM_NATIVE_LIBRARY
    local launcher="$tools/site-mpmd.sh" input="$nml.input"
    export FE_MODE=mpmd
    if [[ $arm == E ]]; then
        export FE_MODE=coupled
        launcher="$tools/mpiexec.sh"
        input="$nml-fe.input"
    fi
    # Use only the example's environment generation. Never submit a nested job.
    dsub() { [[ ${!#} == "$PWD/fe-node-launch.sh" && -x ${!#} ]]; }
    export -f dsub
    bash "$FE_HOME/examples/dida_lingsheng/submit_lingsheng.sh" "$PWD" "$input" >prepare.log 2>&1 ||
        { tail -15 prepare.log; exit 4; }
    unset -f dsub
    mkdir servicepath
    cp "$here/paired_owner.py" servicepath/sitecustomize.py
    {
        printf 'export PYTHONPATH=%q:"$PYTHONPATH"\n' "$PWD/servicepath"
        printf 'export FE_APP_ARGS="%s ${FE_APP_ARGS#-m examples.dida_lingsheng.app } --mpiexec %s --mem-per-node-gib 140"\n' "$here/paired_fe.py" "$launcher"
    } >> fe-worker-env.sh
    cmd=("${replicas[@]}" bash "$tools/site-worker.sh" "$PWD" "$CCS_JOB_ID" "$run/allocation")
    log=log.out
}

prepare_dragon() {
    set +u
    source "$dragon/env.sh"
    set -u
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
    export PBS_NODEFILE="$PWD/nodes" PBS_JOBID="$CCS_JOB_ID" DIDA_LAUNCH_INDEX="$index"
    export DRAGON_ATTACH_DIR="/tmp/dida-paired-$UID-$CCS_JOB_ID-$index"
    if [[ $mode == gtc ]]; then cp "$nml.input" namelists.input
    else cp "$here/dragon-4c.input" namelists.input; fi
    cmd=(python -B "$here/launch.py" "$mode" "$batch" "${hosts[@]}")
    log=dragon.log
}

run_one() (
    dir=$run/r$r/$arm
    mkdir "$dir"
    cd "$dir"
    mkdir ranklogs
    cp "$run/nodes" .
    echo "$arm" > paired-arm
    if ((sweep)); then
        if ((r%2)); then echo up > sweep-order; else echo down > sweep-order; fi
    fi
    for rank in {0..15}; do
        for j in 0 1; do
            echo "rank $((16*j+rank))=${hosts[j]} slot=$((rank*38))-$((rank*38+19))" >> gtc.ranks
            echo "rank $rank=${hosts[j]} slot=$((rank*38))-$((rank*38+19))" >> "${hosts[j]}.ranks"
        done
    done
    case "$arm" in
        C|E) mode=fe; prepare_fe ;;
        G) mode=gtc; prepare_dragon ;;
        D|L) mode=ddict; prepare_dragon ;;
        Q|B) mode=queue; prepare_dragon ;;
        *) exit 2 ;;
    esac
    echo "BEGIN r$r/$arm $(date -Is)"
    date +%s.%N > begin
    code=0
    timeout -k 20s 810 "${cmd[@]}" > "$log" 2>log.err || code=$?
    date +%s.%N > end
    echo "$code" >rc
    echo "END r$r/$arm rc=$code $(date -Is)"
    if ((code)); then
        tail -n 9 log.err "$log" | cut -c1-195 | sed -E 's/[[:xdigit:]]{64}/[redacted]/g'
        exit "$code"
    fi
    py=$dragon/venv/bin/python
    if [[ $mode == fe ]]; then
        "$py" -B "$base/site2/check_replicas.py" "$PWD" "$CCS_JOB_ID"
    else
        "$py" -B "$here/audit.py" "$PWD" "$mode"
    fi
    "$py" -B "$here/verify.py" "$ref" "$PWD" --cycles 4
    "$py" -B "$here/paired_check.py" "$dir" "$arm" "$ref"
    echo "CHECKED r$r/$arm $(date -Is)"
)

r=0
index=0
for order in "$@"; do
    r=$((r+1))
    mkdir "$run/r$r"
    echo "$order" > "$run/r$r/order"
    for ((i=0;i<${#order};i++)); do
        index=$((index+1))
        arm=${order:i:1}
        run_one
    done
done
echo "PAIRED_OK rounds=$r arms=$index"
