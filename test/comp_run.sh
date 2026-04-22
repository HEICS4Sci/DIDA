#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
DIDA_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

source "$DIDA_ROOT/check.sh"

# ── namelist 读取函数 ──
nl_read() {
  grep -i "^[[:space:]]*$1" "$2" | sed 's/!.*//' | awk -F= '{print $2}' | tr -d '[:space:]'
}
nl_read_bool() {
  grep -i "^[[:space:]]*$1" "$2" | sed 's/!.*//' | awk -F= '{print tolower($2)}' | tr -d '[:space:].'
}
nl_read_str() {
  grep -i "^[[:space:]]*$1" "$2" | sed 's/!.*//' \
    | awk -F= '{print $2}' | sed "s/[\"']//g" | tr -d '[:space:]' | tr '[:upper:]' '[:lower:]'
}

# ── 参数解析 ──
force=false
if [[ "$1" == "-f" ]]; then
  force=true
  shift
fi

if (( $# != 2 )); then
  echo '[Error]: Input error!'
  echo '[Usage]: sh run.sh [-f] <work_dir> <namelist>'
  exit 1
fi

work_dir="$1"
namelist="$2"
[[ "$work_dir" != /* ]] && work_dir="$(pwd)/$work_dir"
while [[ "$work_dir" != "/" && "$work_dir" == */ ]]; do
  work_dir="${work_dir%/}"
done
[[ "$namelist" != /* ]] && namelist="$(pwd)/$namelist"

if [[ ! -f "$namelist" ]]; then
  echo '[Error]: namelist.input missing!'
  exit 1
fi

# 从源 namelist 读取 restart_ts，决定是否保留工作目录
restart_ts=$(nl_read restart_ts "$namelist")
[[ -z "$restart_ts" ]] && restart_ts=0
if ! [[ "$restart_ts" =~ ^[0-9]+$ ]]; then
  echo "[WARN] invalid restart_ts='$restart_ts', fallback to 0"
  restart_ts=0
fi
echo "[INFO] restart_ts = $restart_ts"

if [[ $restart_ts -eq 0 ]]; then
  # 全量运行：仅此模式下若目录已存在才需要 -f
  if [[ -d $work_dir ]]; then
    if [[ "$force" == "true" ]]; then
      echo "[INFO] work_dir exists, force overwrite (-f)"
      rm -r "$work_dir"
    else
      echo "[INFO] work_dir exists"
      echo "[INFO] 非断点续跑（restart_ts=0）需加 -f 才能覆盖目录"
      echo "[Usage]: sh run.sh -f <work_dir> <namelist>"
      exit 1
    fi
  fi
  mkdir -p $work_dir
  log_flag_dsub="-oo log.out -eo log.err"
  log_flag_sbatch="--open-mode=truncate "
else
  # 断点续跑：保留目录（含 checkpoint/），日志追加写
  echo "[INFO] 断点续跑模式 (restart_ts=$restart_ts)，保留 $work_dir 目录"
  if [[ ! -d $work_dir ]]; then
    mkdir -p $work_dir
  fi
  log_flag_dsub="-o log.out -e log.err"
  log_flag_sbatch="--open-mode=append -o log.out -e log.err"
fi


# ── 拷贝文件到工作目录 ──
nl_file="$work_dir/namelists.input"
cp "$namelist" "$nl_file"
cp "$DIDA_ROOT/build/dida.exe" "$work_dir/"
cp "$SCRIPT_DIR/scripts/ai_models.py" "$work_dir/"
cp "$SCRIPT_DIR/scripts/init_members.py" "$work_dir/"
cp "$SCRIPT_DIR/submit/$DIDA_PLATFORM.sh" "$work_dir/"

# ── 读取 namelist 参数 ──
atm_ensemble_total=$(nl_read atm_ensemble_total "$nl_file")
ai_use_python=$(nl_read_bool ai_use_python "$nl_file")
ai_share_process=$(nl_read_bool ai_share_process "$nl_file")
da_stride=$(nl_read da_stride "$nl_file")
da_px=$(nl_read da_px "$nl_file")
da_py=$(nl_read da_py "$nl_file")
ai_model_name=$(nl_read_str ai_model_name "$nl_file")
[[ -z "$ai_model_name" ]] && ai_model_name=fengwu
[[ -z "$da_px" ]] && da_px=0
[[ -z "$da_py" ]] && da_py=0

if [[ "$da_px" != "0" && "$da_py" != "0" ]]; then
  if ! [[ "$da_px" =~ ^[0-9]+$ && "$da_py" =~ ^[0-9]+$ && "$da_stride" =~ ^[0-9]+$ ]]; then
    echo "[Error]: da_px/da_py/da_stride 必须为整数。da_px=$da_px da_py=$da_py da_stride=$da_stride"
    exit 1
  fi
  if (( da_px * da_py != da_stride )); then
    echo "[Error]: da_px*da_py 必须等于 da_stride。da_px=$da_px da_py=$da_py da_stride=$da_stride"
    exit 1
  fi
fi

# ── 计算进程数 ──
num_proc_ai=$atm_ensemble_total
num_proc_da=$da_stride
if [[ "$ai_use_python" == "true" ]]; then
  num_proc=`expr $num_proc_ai + $num_proc_da`
else
  if [[ "$ai_share_process" == "true" ]]; then
    num_proc=$num_proc_da
  else
    num_proc=`expr $num_proc_ai + $num_proc_da`
  fi
fi

echo "[INFO] atm_ensemble_total = $atm_ensemble_total"
echo "[INFO] num_proc_ai = $num_proc_ai, num_proc_da = $num_proc_da, num_proc = $num_proc"
echo "[INFO] ai_use_python = $ai_use_python, ai_share_process = $ai_share_process"
echo "[INFO] ai_model_name = $ai_model_name"

cd "$work_dir"

export DIDA_ROOT
export atm_ensemble_total ai_use_python num_proc_ai num_proc_da num_proc ai_model_name
export py_script="ai_models.py"
export namelist_path="namelists.input"
# 可选：在 comp_run.sh 内指定节点文件（每行一个节点名），供 kp-rankfile-comp-run.sh 使用。
# 示例：
#   export NODES_FILE="$SCRIPT_DIR/nodes.txt"
#   nodes.txt 内容:
#     cn23139
#     cn23140
export NODES_FILE="$SCRIPT_DIR/nodes-comp-run.txt"
if [[ -n "${NODES_FILE:-}" ]]; then
  [[ "$NODES_FILE" != /* ]] && NODES_FILE="$SCRIPT_DIR/$NODES_FILE"
  if [[ ! -f "$NODES_FILE" ]]; then
    echo "[Error]: NODES_FILE not found: $NODES_FILE"
    exit 1
  fi
  export NODES_FILE
  echo "[INFO] use custom NODES_FILE: $NODES_FILE"
fi

if [[ "$DIDA_PLATFORM" == "x86" ]]; then
  if [[ "$ai_model_name" == "fengwu" ]]; then
    export OMP_NUM_THREADS=4
  else
    export OMP_NUM_THREADS=4
  fi
  ntasks_per_node=`expr 64 / $OMP_NUM_THREADS`
  mo_num=`expr $num_proc % $ntasks_per_node`
  if [ $mo_num -gt "0" ]; then
      mo_num=1
  fi
  num_nodes=`expr $num_proc / $ntasks_per_node + $mo_num`
  echo "[INFO] $OMP_NUM_THREADS/proc, $ntasks_per_node procs/node, $num_nodes nodes"

  JOB_NAME="${work_dir##*/}"
  sbatch --exclusive -J $JOB_NAME -N $num_nodes -n $num_proc  -p intel --ntasks-per-node=$ntasks_per_node -o log.out -e log.err $log_flag_sbatch x86.sh
  # sbatch --exclusive -J "$work_dir" -N $num_nodes -n $num_proc  -p intel_expr --ntasks-per-node=$ntasks_per_node -o log.out -e log.err x86.sh
  watch -n 1 'squeue; tail -n 10 log.out'
elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
  cp "$SCRIPT_DIR/submit/kp-letkf.sh" .
  cp "$SCRIPT_DIR/submit/kp-ai.sh" .
  cp "$SCRIPT_DIR/submit/kp-numa-launch.sh" .
  cp "$SCRIPT_DIR/submit/kp-drun.sh" .
  cp "$SCRIPT_DIR/submit/kp-drun-helper.sh" .
  cp "$SCRIPT_DIR/submit/kp-memcheck.sh" .
  cp "$SCRIPT_DIR/submit/kp-memcheck-helper.sh" .
  cp "$SCRIPT_DIR/submit/kp-comp-run.sh" .
  cp "$SCRIPT_DIR/submit/kp-rankfile-comp-run.sh" .
  # cp "$SCRIPT_DIR/submit/kp-evd.sh" .
  chmod +x *.sh
  export OMP_NUM_THREADS=36  # 根据需要设置
  export ntasks_per_node_da=16
  export ntasks_per_node_ai=16
  export num_nodes_da=$(( (num_proc_da + ntasks_per_node_da - 1) / ntasks_per_node_da ))
  export num_nodes_ai=$(( (num_proc_ai + ntasks_per_node_ai - 1) / ntasks_per_node_ai ))
  export num_nodes=$((num_nodes_da + num_nodes_ai))
  export rack_count=$(( (num_nodes + 128 - 1) / 128 ))
  echo "[INFO] $OMP_NUM_THREADS cores/proc"
  echo "[INFO] DA: $ntasks_per_node_da procs/node, $num_nodes_da nodes"
  echo "[INFO] AI: $ntasks_per_node_ai procs/node, $num_nodes_ai nodes"
  echo "[INFO] rack_count (ceil(num_nodes/128)) = $rack_count"

  # dsub 任务名：work_dir 最后一段，如 …/test/validate-16.3 → validate-16.3
  JOB_NAME="${work_dir##*/}"

  sh ./kp-comp-run.sh
elif [[ "$DIDA_PLATFORM" == "sw" ]]; then
  if [[ "$ai_use_python" == "true" ]]; then
    echo '[Error]: SW has no support for ai_use_python. Please change ai_use_python to .false.!'
    exit 1
  else
    bsub -J "$work_dir" -p -o "$work_dir.log" -q q_share -share_size 15000 -host_stack 4096 -cache_size 0 -cgsp 64 -mpecg 1 -b -n $num_proc -exclu ./dida.exe namelists.input
  fi
else
  echo "Unknown DIDA_PLATFORM: $DIDA_PLATFORM"
  exit 1
fi
