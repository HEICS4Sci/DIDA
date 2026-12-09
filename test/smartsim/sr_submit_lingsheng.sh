#!/bin/bash
# Submit DIDA to lingsheng as ONE dsub job driven by SmartSim (no FusionEngine).
# Mirrors the FE arm's allocation shape (2 nodes, q_hpcapp, hmpi, cpu=36;mem=200G,
# node exclusions from DIDA/test/run.sh:201) so the two launch schemes stay
# comparable.
#
# Usage (login node):
#   [SR_WORK=...] [JOB_NAME=...] bash sr_submit_lingsheng.sh
#
# Environment:
#   SR_WORK      work dir (staging + logs). Default ~/fe-smartsim/run-sr
#   SR_NMLIST    namelists.input with comm_middleware='smartsim'.
#                Default: derived from the FE run's namelist.
#   SR_NODES     optional comma list override (else from CCS_ALLOC_FILE)
set -euo pipefail

SR_WORK=${SR_WORK:-$HOME/fe-smartsim/run-sr}
MPIEXEC_BIN=${MPIEXEC_BIN:-/work_ssd/software/HPCKit/25.2.1/hmpi/gcc/release/hmpi/bin/mpirun}
FE_HOME=${FE_HOME:-$HOME/FusionEngine}
DIDA_ROOT=${DIDA_ROOT:-$HOME/DIDA-master}
SR_PYTHON=$HOME/smartsim-stack/software/python3.11/bin/python3

mkdir -p "$SR_WORK"
SR_WORK="$(cd -- "$SR_WORK" && pwd -P)"

# ---- namelist: same shape as the FE arm, middleware switched -------------
if [[ -z "${SR_NMLIST:-}" ]]; then
  sed "s|comm_middleware *='fe'|comm_middleware='smartsim'|; s|comm_middleware *= 'fe'|comm_middleware = 'smartsim'|" \
      "$HOME/fe-coupled/run-fe/namelists.input" > "$SR_WORK/namelists.input"
else
  cp -f "$SR_NMLIST" "$SR_WORK/namelists.input"
fi

# ---- staging (mirrors submit_lingsheng.sh, minus the engine) -------------
cp -f "$DIDA_ROOT/test/smartsim/driver.py" "$SR_WORK/driver.py"
cp -f "$FE_HOME/examples/dida_lingsheng/dida_rank_wrapper.sh" "$SR_WORK/dida_rank_wrapper.sh"
sed -e "s|/home/share/nsls_zhangmy/fe-coupled/run-fe|$SR_WORK|g" \
    "$HOME/fe-coupled/run-fe/dida_env.sh" > "$SR_WORK/dida_env.sh"
sed -e "s|/home/share/nsls_zhangmy/fe-coupled/run-fe|$SR_WORK|g" \
    -e "s|DIDA_FE_BUILD='/home/share/nsls_zhangmy/DIDA-master/build-fe/build'|DIDA_FE_BUILD='$DIDA_ROOT/build-smartsim/build'|" \
    "$HOME/fe-coupled/run-fe/dida_job.env" > "$SR_WORK/dida_job.env"
chmod +x "$SR_WORK/dida_rank_wrapper.sh"

# ---- job script ----------------------------------------------------------
cat > "$SR_WORK/sr_worker.sh" <<TEMPLATE
#!/bin/bash
set -euo pipefail
WORK='$SR_WORK'
cd "\$WORK"
source "$DIDA_ROOT/kp.sourceme" >/dev/null 2>&1 || true
source "$HOME/smartsim-stack/smartsim-env.sh"
export DIDA_WORK_DIR="\$WORK"
export DIDA_NMLIST="\$WORK/namelists.input"
export MPIEXEC_BIN='$MPIEXEC_BIN'
export SR_NODES='${SR_NODES:-}'
export SR_DB_PORT=\${SR_DB_PORT:-6799}
exec "$SR_PYTHON" "\$WORK/driver.py"
TEMPLATE
chmod +x "$SR_WORK/sr_worker.sh"

# ---- submit (baseline dsub flags of DIDA/test/run.sh:201) ----------------
source "$DIDA_ROOT/kp.sourceme" >/dev/null 2>&1 || true
JOB_NAME=${JOB_NAME:-sr-dida-1}
dsub -q q_hpcapp -nn 2 -nl '!cn12038,!cn12039' --mpi hmpi -R "cpu=36;mem=200G" \
  -n "$JOB_NAME" --replica 2 -o "$SR_WORK/log.out" -e "$SR_WORK/log.err" \
  "$SR_WORK/sr_worker.sh"
echo "[sr-submit] submitted; work dir: $SR_WORK"
