#!/bin/bash
# AI 模型本地推理测试：在线生成 sbatch 脚本并提交
# 用法：bash ai_models_test.sh [model] [resolution] [runs]
# 示例：bash ai_models_test.sh fuxi 9km 3
# 示例：bash ai_models_test.sh fengwu 25km 3
# 示例：bash ai_models_test.sh fengwu 100km 3
set -e
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"

partition="${SLURM_PARTITION:-intel}"
# 默认参数（可与 ai_models_test.py 一致）
model="${1:-fuxi}"
resolution="${2:-9km}"
runs="${3:-3}"
export OMP_NUM_THREADS=4
procs=16
# export OMP_NUM_THREADS=8
# procs=8
# export OMP_NUM_THREADS=16
# procs=4
# export OMP_NUM_THREADS=32
# procs=2

export I_MPI_DEBUG="${I_MPI_DEBUG:-5}"
export I_MPI_PIN_DOMAIN=omp:compact
export KMP_AFFINITY=granularity=fine,compact,1,0
export LD_LIBRARY_PATH=/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/mpi/2021.13/opt/mpi/libfabric/lib:${LD_LIBRARY_PATH:-}

PY="${PY:-/online1/thdida_group/share/miniconda3/envs/dida26new/bin/python}"
log_base="ai_models_test_${model}_${resolution}_${OMP_NUM_THREADS}t"

# 生成临时 sbatch 脚本
SBATCH_FILE="${SCRIPT_DIR}/${log_base}.sbatch"
cat > "$SBATCH_FILE" << EOF
#!/bin/bash
#SBATCH --job-name=ai_${model}_${resolution}
#SBATCH --partition=${partition}
#SBATCH --nodes=1
#SBATCH --ntasks=${procs}
#SBATCH --exclusive
#SBATCH --output=${SCRIPT_DIR}/${log_base}_%j.log
#SBATCH --error=${SCRIPT_DIR}/${log_base}_%j.log
# 自动生成，运行：$PY ai_models_test.py --model $model --resolution $resolution --runs $runs
export OMP_NUM_THREADS=${OMP_NUM_THREADS}
export I_MPI_DEBUG=${I_MPI_DEBUG}
export I_MPI_PIN_DOMAIN=omp:compact
export KMP_AFFINITY=granularity=fine,compact,1,0
export LD_LIBRARY_PATH=${LD_LIBRARY_PATH}
cd "$SCRIPT_DIR"
mpirun -n ${procs} "$PY" ai_models_test.py --model ${model} --resolution ${resolution} --runs ${runs}
EOF

echo "[ai_models_test] Generated sbatch script: $SBATCH_FILE"
echo "[ai_models_test] Submitting: model=$model resolution=$resolution runs=$runs procs=$procs"
sbatch "$SBATCH_FILE"
echo "[ai_models_test] Logs: ${log_base}_<jobid>.log"
