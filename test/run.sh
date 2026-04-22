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
  cp "$SCRIPT_DIR/submit/kp-rankfile.sh" .
  cp "$SCRIPT_DIR/submit/kp-numa-launch.sh" .
  cp "$SCRIPT_DIR/submit/kp-drun.sh" .
  cp "$SCRIPT_DIR/submit/kp-drun-helper.sh" .
  cp "$SCRIPT_DIR/submit/kp-memcheck.sh" .
  cp "$SCRIPT_DIR/submit/kp-memcheck-helper.sh" .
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
  
  USE_DRUN=0
  # if [[ "$USE_DRUN" == "1" ]]; then
  #   REPLICA="-rpn 16"
  #   KPSH=./kp-drun.sh
  # else
  REPLICA="--replica $num_nodes $log_flag_dsub"
  # REPLICA="--topology rack[count=${rack_count}] --replica $num_nodes $log_flag_dsub"
  KPSH=./kp.sh
  # fi
  # --topology "rack[count=${rack_count}]"

  # dsub -q q_dida -nl !cn10409,!cn10473,!cn10505,!cn10521,!cn10529,!cn10533,!cn10535,!cn10536,!cn10537,!cn09090,!cn09091 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_ky_debug --topology "rack[count=${rack_count}]" -nl !cn04884 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_ky_perf1 --topology "rack[count=${rack_count}]" -nl !cn09669,!cn09926,!cn09990,!cn10022,!cn10038,!cn10046,!cn10050,!cn10052,!cn10053,!cn10054,!cn15825,!cn16466,!cn17684,!cn17716,!cn17732,!cn17741,!cn17745,!cn17747,!cn17748,!cn17749,!cn18139,!cn19228,!cn19261,!cn19277,!cn19285,!cn19289,!cn19291,!cn19292,!cn19293,!cn10054,!cn17749,!cn19293,!cn04884,!cn07143,!cn07368,!cn07384,!cn07392,!cn07396,!cn07398,!cn07399 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_ky_perf1 --topology "rack[count=${rack_count}]" -nl !cn17731,!cn17994,!cn18122,!cn18188,!cn18236,!cn18244,!cn18248,!cn18250,!cn18251,!cn18252,!cn17716,!cn17732,!cn17741,!cn17745,!cn17747,!cn17748,!cn17749,!cn18139,!cn19228,!cn19261,!cn19277,!cn19285,!cn19289,!cn19291,!cn19292,!cn19293,!cn10054,!cn17749,!cn19293,!cn04884,!cn07143,!cn07368,!cn07384,!cn07392,!cn07396,!cn07398,!cn07399 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_ky_perf1 -nl !cn01404,!cn18319,!cn07414,!cn01916,!cn02102,!cn01668,!cn01782,!cn00383,!cn01280,!cn01392,!cn00385,!cn00385,!cn01972,!cn01991,!cn01980,!cn01986,!cn01802,!cn01524,!cn01005,!cn01224,!cn00326,!cn01427,!cn01630,!cn01755,!cn00335,!cn02075,!cn00781,!cn00481,!cn01700,!cn01364,!cn00974,!cn00406,!cn00536,!cn02025,!cn01815,!cn01646,!cn02210,!cn02280,!cn00718,!cn00274,!cn00397,!cn01035,!cn01245,!cn01246,!cn01255,!cn00550,!cn01388 -nn $num_nodes  -n "$JOB_NAME" -x job  $REPLICA $KPSH
  
  # dsub -q q_ap3 -nl !cn01404,!cn18319,!cn07414,!cn01916,!cn02102,!cn01668,!cn01782,!cn00383,!cn01280,!cn01392,!cn00385,!cn00385,!cn01972,!cn01991,!cn01980,!cn01986,!cn01802,!cn01524,!cn01005,!cn01224,!cn00326,!cn01427,!cn01630,!cn01755,!cn00335,!cn02075,!cn00781,!cn00481,!cn01700,!cn01364,!cn00974,!cn00406,!cn00536,!cn02025,!cn01815,!cn01646,!cn02210,!cn02280,!cn00718,!cn00274,!cn00397,!cn01035,!cn01245,!cn01246,!cn01255,!cn00550,!cn01388 -nn $num_nodes  -n "$JOB_NAME" -x job  $REPLICA $KPSH
  # dsub -q q_ky_perf1 -nl !cn[01328,01331,10338,10588,10596,10664,10670-10671,22000],!cn13092,!cn09964,!cn09946,!cn09333,!cn09634,!cn10027,!cn02492,!cn[01328,01331,10338,10588,10664,10670-10671] -nn $num_nodes  -n "$JOB_NAME" -x job  $REPLICA $KPSH
  dsub -q q_ky_perf1 -nl !cn13325,!cn14790,!cn08452,!cn05994,!cn05973,!cn05770,!cn05759,!cn23150,!cn23151,!cn23268,!cn23259,!cn23246,!cn23254,!cn23258,!cn[01328,01331,10338,10588,10596,10664,10670-10671,22000],!cn13092,!cn09964,!cn09946,!cn09333,!cn09634,!cn10027,!cn02492,!cn[01328,01331,10338,10588,10664,10670-10671] -nn $num_nodes  -n "$JOB_NAME" -x job  $REPLICA $KPSH
  # dsub -q q_ap3 -nl !cn[01328,01331,10338,10588,10596,10664,10670-10671,22000],!cn13092,!cn09964,!cn09946,!cn09333,!cn09634,!cn10027,!cn02492,!cn[01328,01331,10338,10588,10664,10670-10671] -nn $num_nodes  -n "$JOB_NAME" -x job  $REPLICA $KPSH
  # dsub -q q_ap3 -nl !cn09964,!cn09946,!cn09333,!cn09634,!cn10027,!cn02492,!cn[01328,01331,10338,10588,10664,10670-10671] -nn $num_nodes  -n "$JOB_NAME" -x job  $REPLICA $KPSH
  # dsub -q q_ky_perf1 -nl cn[00374,00519,00581,00669,00676,00803,00980,01267,01336,01342,01562,01639,01742,01749,01957,01973,02195,02289,02589,02600,02635,02720,02882-02883,02942,02950,02968,02979,03111,03117,03138,03165,03311,03521,03548,04131,04177,04180,04252,04257,04486,04612,04649,04766,04795,04860,04866,04959,05024,05037,05060,05165,05249,05272,05363,05374,05407,05435,05635,05659,05684,05727,05813,05933,05992,06159,06328,06350,06406-06407,06528,06692,06892-06893,07050,07064,07230,07363,07390,07769,07776,07817,07832,07921,07981,08001,08080,08143,08146-08147,08295,08333,08354,08522,08664,08673,08810,08937,09017,09164,09417,09457,09515,09539,09684,09706,09735,09759,09872,09883,10035,10057,10081,10189,10236,10273,10319,10346,10376,10420,10441,10550,10996,11075,11484,11590,11632,11650,11792,11809,11858,11891,11908,11936,11946,12026,12046,12114,12126,12154,12185,12192,12217,12238,12246,12253,12312,12499,12628,12690,12828,12834,12905,12969,12985-12986,13012,13049,13066,13075,13155,13173,13218,13355,13538,13658,13754,13783,13867,13883,13927,14074-14075,14101,14266,14325,14354,14368,14398,14489,14687,14724,14794,14877,14948,15177,15224,15635,15674,15760,15810,15989,15997,16020,16046,16188,16372,16589,16648,16684,16726,16796,16884,16919,17140,17266,17348,17396,17435,17438,17559-17560,17714,17748,17879,17950,17967,18087,18129,18214,18272,18311,18491,18574,19660,19808,19890,19948,19953,19998,20057,20339,20644,20679,20766,20782,20830,20919,20973,21026,21817,21933,21964,22018,22178,02492,09333,09634,10027,01328,10338,01331] -nn $num_nodes  -n "$JOB_NAME" -x job  $REPLICA $KPSH
  
  # dsub -q q_ap3 -nl !cn01404,!cn18319,!cn07414,!cn01916,!cn02102,!cn01668,!cn01782,!cn00383,!cn01280,!cn01392,!cn00385,!cn00385,!cn01972,!cn01991,!cn01980,!cn01986,!cn01802,!cn01524,!cn01005,!cn01224,!cn00326,!cn01427,!cn01630,!cn01755,!cn00335,!cn02075,!cn00781,!cn00481,!cn01700,!cn01364,!cn00974,!cn00406,!cn00536,!cn02025,!cn01815,!cn01646,!cn02210,!cn02280,!cn00718,!cn00274,!cn00397,!cn01035,!cn01245,!cn01246,!cn01255,!cn00550,!cn01388 -nn $num_nodes -rpn 16 -n "$JOB_NAME" -x job  ./kp-drun.sh
  # dsub -q q_ky_perf1 -nl !cn04609,!cn21128,!cn22015,!cn22019,!cn22000,!cn22012,!cn01404,!cn18319,!cn07414,!cn01916,!cn02102,!cn01668,!cn01782,!cn00383,!cn01280,!cn01392,!cn00385,!cn00385,!cn01972,!cn01991,!cn01980,!cn01986,!cn01802,!cn01524,!cn01005,!cn01224,!cn00326,!cn01427,!cn01630,!cn01755,!cn00335,!cn02075,!cn00781,!cn00481,!cn01700,!cn01364,!cn00974,!cn00406,!cn00536,!cn02025,!cn01815,!cn01646,!cn02210,!cn02280,!cn00718,!cn00274,!cn00397,!cn01035,!cn01245,!cn01246,!cn01255,!cn00550,!cn01388 -nn $num_nodes -rpn 16 -n "$JOB_NAME" -x job  ./kp-drun.sh

  # MEM check
  # dsub -q q_ky_perf1 -nl !cn01404,!cn18319,!cn07414,!cn01916,!cn02102,!cn01668,!cn01782,!cn00383,!cn01280,!cn01392,!cn00385,!cn00385,!cn01972,!cn01991,!cn01980,!cn01986,!cn01802,!cn01524,!cn01005,!cn01224,!cn00326,!cn01427,!cn01630,!cn01755,!cn00335,!cn02075,!cn00781,!cn00481,!cn01700,!cn01364,!cn00974,!cn00406,!cn00536,!cn02025,!cn01815,!cn01646,!cn02210,!cn02280,!cn00718,!cn00274,!cn00397,!cn01035,!cn01245,!cn01246,!cn01255,!cn00550,!cn01388 -nn $num_nodes -rpn 16 -n "$JOB_NAME" -x job  ./kp-memcheck.sh
  
  # dsub -q q_xue -nn $num_nodes  -n "$JOB_NAME" -x job  $REPLICA $KPSH
  # dsub -q q_ky_perf1 -nl !cn16856,!cn18653,!cn10054,!cn17321,!cn18770,!cn20747,!cn19442,!cn20745,!cn15855,!cn19276,!cn15260,!cn16155,!cn19492,!cn10054,!cn17316,!cn17359,!cn17707,!cn17780,!cn17812,!cn17828,!cn17836,!cn17840,!cn17842,!cn17843,!cn17844,!cn18144,!cn18344,!cn18400,!cn18404,!cn18407,!cn18408,!cn18409,!cn18408,!cn17842,!cn17843,!cn13808,!cn17731,!cn17994,!cn18122,!cn18188,!cn18236,!cn18244,!cn18248,!cn18250,!cn18251,!cn18252,!cn17716,!cn17732,!cn17741,!cn17745,!cn17747,!cn17748,!cn17749,!cn18139,!cn19228,!cn19261,!cn19277,!cn19285,!cn19289,!cn19291,!cn19292,!cn19293,!cn10054,!cn17749,!cn19293,!cn04884,!cn07143,!cn07368,!cn07384,!cn07392,!cn07396,!cn07398,!cn07399 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_ky_perf1 -nl !cn09669,!cn09926,!cn09990,!cn10022,!cn10038,!cn10046,!cn10050,!cn10052,!cn10053,!cn10054,!cn15825,!cn16466,!cn17684,!cn17716,!cn17732,!cn17741,!cn17745,!cn17747,!cn17748,!cn17749,!cn18139,!cn19228,!cn19261,!cn19277,!cn19285,!cn19289,!cn19291,!cn19292,!cn19293,!cn10054,!cn17749,!cn19293,!cn04884,!cn07143,!cn07368,!cn07384,!cn07392,!cn07396,!cn07398,!cn07399 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_ky_debug -nl !cn00002,!cn03622 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_ky_perf1 -nl !cn03585,!cn03600,!cn10076,!cn10087,!cn10089,!cn10103,!cn10104,!cn10114,!cn10115,!cn10128,!cn10130,!cn10139,!cn10140,!cn10154,!cn10178,!cn10188,!cn10189,!cn10203,!cn10204,!cn10215,!cn10218,!cn10228,!cn10229,!cn10242,!cn10244,!cn10252,!cn10253,!cn10263,!cn10273,!cn10274,!cn10284,!cn10285,!cn10293,!cn10294,!cn10301,!cn10302,!cn10311,!cn10312,!cn10323,!cn04636,!cn04293,!cn10078,!cn10085,!cn10086,!cn10093,!cn10094,!cn10101,!cn10102,!cn10109,!cn10110,!cn10117,!cn10118,!cn10126,!cn10143,!cn10151,!cn10152,!cn10159,!cn10160,!cn10168,!cn10169,!cn10176,!cn10177,!cn10184,!cn10185,!cn10192,!cn10193,!cn10201,!cn10208,!cn10209,!cn10216,!cn10217,!cn10224,!cn10225,!cn10232,!cn10233,!cn10240,!cn10241,!cn10249,!cn08169,!cn04316,!cn04317,!cn04318,!cn04320,!cn04321,!cn04322,!cn04323,!cn04324,!cn04325,!cn04326,!cn04327,!cn04329,!cn04330,!cn04331,!cn04333,!cn04334,!cn04335,!cn04336,!cn04337,!cn04338,!cn04339,!cn04340,!cn04341,!cn04342,!cn04343,!cn04344,!cn04345,!cn04346,!cn04347,!cn04348,!cn04349,!cn04350,!cn04351,!cn04352,!cn04353,!cn04354,!cn04355,!cn04356,!cn04357,!cn04358,!cn04359,!cn04360,!cn04361,!cn04362,!cn04363,!cn04364,!cn04365,!cn04366,!cn04367,!cn04368,!cn04370,!cn04371,!cn04372,!cn04373,!cn04374,!cn04375,!cn04376,!cn04377,!cn04378,!cn04379,!cn04380,!cn04381,!cn04382,!cn04383,!cn04384,!cn04385,!cn04386,!cn04387,!cn04388,!cn04389,!cn04390,!cn04392,!cn04393,!cn04394,!cn04395,!cn04396,!cn04397,!cn04398,!cn04399,!cn04400,!cn04401,!cn04402,!cn04403,!cn04404,!cn04405,!cn04406,!cn04407,!cn04408,!cn04409,!cn04410,!cn04411,!cn04412,!cn04413,!cn04414,!cn04415,!cn04416,!cn04417,!cn04418,!cn04419,!cn04420,!cn04421,!cn04422,!cn04423,!cn04424,!cn04425,!cn04426,!cn04427,!cn04428,!cn04429,!cn04432,!cn04433,!cn04434,!cn04435,!cn04436,!cn04437,!cn04438,!cn04439,!cn04440,!cn04441,!cn04442,!cn04443,!cn04444,!cn04445,!cn04446,!cn04447,!cn04448,!cn04449,!cn04450,!cn04451,!cn04452,!cn04453,!cn04454,!cn04455,!cn04456,!cn04457,!cn04458,!cn04459,!cn04460,!cn04461,!cn04462,!cn04463,!cn04464,!cn04465,!cn04466,!cn04467,!cn04468,!cn04469,!cn04470,!cn04471,!cn04472,!cn04473,!cn04474,!cn04475,!cn04476,!cn04477,!cn04478,!cn04479,!cn04480,!cn04481,!cn04482,!cn04483,!cn04484,!cn04485,!cn04486,!cn04487,!cn04488,!cn04489,!cn04490,!cn04491,!cn04492,!cn04493,!cn04494,!cn04495,!cn04496,!cn04497,!cn04498,!cn04499,!cn04501,!cn04502,!cn04503,!cn04504,!cn04505,!cn04506,!cn04507,!cn04508,!cn04509,!cn04510,!cn04511,!cn04512,!cn04513,!cn04514,!cn04515,!cn04516,!cn04517,!cn04518,!cn04519,!cn04520,!cn04521,!cn04522,!cn04523,!cn04524,!cn04525,!cn04526,!cn04527,!cn04528,!cn04529,!cn04530,!cn04531,!cn04533 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_ky_debug -nl !cn06280,!cn06281,!cn06282,!cn06283,!cn06284,!cn06285,!cn06286,!cn06287,!cn06288,!cn06289,!cn06290,!cn06291,!cn06292,!cn06293,!cn06294,!cn06295,!cn06296,!cn06297,!cn06433,!cn06324,!cn06213 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_ky_perf1 -nl !cn09637,!cn09675,!cn09706,!cn09721,!cn09723,!cn10480,!cn10493,!cn10501,!cn10533,!cn11296,!cn11392,!cn10043,!cn10048,!cn10058,!cn10068,!cn10089,!cn10125,!cn10159,!cn10169,!cn10207,!cn10208,!cn10221,!cn10229,!cn10260,!cn10276,!cn10299,!cn10359,!cn10373,!cn10376,!cn10383,!cn10409,!cn10419,!cn10425,!cn10654,!cn10659,!cn10740,!cn11296,61!cn11392,!cn04237,!cn04271,!cn04373,!cn04407,!cn04411,!cn04534,!cn04572,!cn04591,!cn04676,!cn04784,!cn04975,!cn04976,!cn05018,!cn05069,!cn05439,!cn05490,!cn05756,!cn05820,!cn07333,!cn07341,!cn07389,!cn07514,!cn07520,!cn07585,!cn08126,!cn08216,!cn08288,!cn08289,!cn08845,!cn08860,!cn08861,!cn08918,!cn08945,!cn09267,!cn09280,!cn09436,!cn09447,!cn11234,!cn11513,!cn12362,!cn12374,!cn12353,!cn12332,!cn12394,!cn12377,!cn12376,!cn12364,!cn12395,!cn12386,!cn16622,!cn12458,!cn16738,!cn10710,!cn10155,!cn10710,!cn16134,!cn16966,!cn16882,!cn16883,!cn16884,!cn16885,!cn16886,!cn16887,!cn16888,!cn16889,!cn16890,!cn16892,!cn16893,!cn16894,!cn16896,!cn16897,!cn16898,!cn16899,!cn16900,!cn16901,!cn16902,!cn16903,!cn16905,!cn16907,!cn16908,!cn16910,!cn16911,!cn16913,!cn16916,!cn16917,!cn16918,!cn16919,!cn16920,!cn16921,!cn16922,!cn16924,!cn16925,!cn16926,!cn16927,!cn16931,!cn16932,!cn16933,!cn16935,!cn16936,!cn16937,!cn16938,!cn16939,!cn16940,!cn16941,!cn16943,!cn16944,!cn16945,!cn16946,!cn16947,!cn16948,!cn16949,!cn16952,!cn16953,!cn16954,!cn16955,!cn16956,!cn16958,!cn16959,!cn16960,!cn16961,!cn16962,!cn16963,!cn16967,!cn16969,!cn16970,!cn16971,!cn16972,!cn16973,!cn16974,!cn16975,!cn16976,!cn16977,!cn16978,!cn16980,!cn16981,!cn16982,!cn16984,!cn16985,!cn16986,!cn16987,!cn16988,!cn16989,!cn16990,!cn16991,!cn16993,!cn16994,!cn16995,!cn16996,!cn16997,!cn16998,!cn16999,!cn17000,!cn17001,!cn17002,!cn17004,!cn17005,!cn17006,!cn17007,!cn17008,!cn17025,!cn17027,!cn17028,!cn17029,!cn17031,!cn17032,!cn17034,!cn17035,!cn17036,!cn17037,!cn17038,!cn17039,!cn17040,!cn17041,!cn17042,!cn17044,!cn17045,!cn17047,!cn17049,!cn17050,!cn17052,!cn17053,!cn17055,!cn17057,!cn17058,!cn17059,!cn17060,!cn17061,!cn17062,!cn17064,!cn17065,!cn17066,!cn17067,!cn17070,!cn17071,!cn17072,!cn17073,!cn17076,!cn17078,!cn17081,!cn17083,!cn17086,!cn17087,!cn17088,!cn17089,!cn17090,!cn17091,!cn17092,!cn17093,!cn17094,!cn17095,!cn17097,!cn17098,!cn17101,!cn17104,!cn17105,!cn17106,!cn17107,!cn17108,!cn17111,!cn17112,!cn17114,!cn17115,!cn17117,!cn17118,!cn17119,!cn17120,!cn17122,!cn17124,!cn17126,!cn17127,!cn17128,!cn17129,!cn17130,!cn17131,!cn17132,!cn17133,!cn17134,!cn17136,!cn17137,!cn17138,!cn17139,!cn17144,!cn17145,!cn17147,!cn17149,!cn17150,!cn17151,!cn17152,!cn17153,!cn17155,!cn17156,!cn17157,!cn17158,!cn17159,!cn17160,!cn17161,!cn17162,!cn17163,!cn17164,!cn17165,!cn17166,!cn17167,!cn17168,!cn17169,!cn17170,!cn10968,!cn10948,!cn10961,!cn10946,!cn10952,!cn10956,!cn10969 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_ky_perf1 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_eapp -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  \
  #   -nl !cn01231,!cn01415,!cn01446,!cn01486,!cn01501,!cn01508,!cn01531,!cn01939,!cn02009,!cn02021,!cn02027,!cn02527,!cn02724,!cn02777,!cn03489,!cn03530,!cn03722,!cn03727,!cn03823,!cn03831,!cn03987,!cn04092,!cn04747,!cn04750,!cn04769,!cn04840,!cn04857,!cn05096,!cn05252,!cn05835,!cn05839,!cn06053,!cn06092,!cn06107,!cn06138,!cn06308,!cn06374,!cn06617,!cn06804,!cn07103,!cn07594,!cn07611,!cn08369,!cn09724,!cn09927,!cn09955,!cn10141,!cn10162,!cn10188,!cn10237,!cn10724,!cn11148,!cn11163,!cn11419,!cn11674,!cn11707,!cn11710,!cn09192,!cn07408,!cn02542,!cn01162,!cn01210,!cn01253,!cn01444,!cn01477,!cn01525,!cn01944,!cn01951,!cn02044,!cn02447,!cn02449,!cn02490,!cn02492,!cn02773,!cn02981,!cn03311,!cn03520,!cn03776,!cn03795,!cn03811,!cn03824,!cn03993,!cn04003,!cn04012,!cn04066,!cn04091,!cn04497,!cn04548,!cn04581,!cn04749,!cn04764,!cn05010,!cn05025,!cn05084,!cn05258,!cn05274,!cn05291,!cn05337,!cn05363,!cn05548,!cn05557,!cn05866,!cn06031,!cn06305,!cn06354,!cn06574,!cn06590,!cn06604,!cn06641,!cn06896,!cn07402,!cn07604,!cn07629,!cn08433,!cn09187,!cn09687,!cn09863,!cn10180,!cn10181,!cn10196,!cn10216,!cn10687,!cn10891,!cn10896,!cn10937,!cn11007,!cn11137,!cn11159,!cn11195,!cn11236,!cn11454,!cn11651,!cn11667,!cn11763,!cn01176,!cn01195,!cn01200,!cn01241,!cn01255,!cn01413,!cn01432,!cn01439,!cn01480,!cn01942,!cn02468,!cn02470,!cn02506,!cn02519,!cn02534,!cn02701,!cn02709,!cn02733,!cn02746,!cn02797,!cn02949,!cn02989,!cn03001,!cn03021,!cn03046,!cn03048,!cn03058,!cn03267,!cn03287,!cn03465,!cn03467,!cn03472,!cn03481,!cn03526,!cn03529,!cn03539,!cn03731,!cn03743,!cn03768,!cn03828,!cn04031,!cn04063,!cn04526,!cn04532,!cn04536,!cn04539,!cn04582,!cn04761,!cn04787,!cn04825,!cn04834,!cn05006,!cn05052,!cn05053,!cn05078,!cn05102,!cn05253,!cn05257,!cn05280,!cn05331,!cn05366,!cn05540,!cn05621,!cn05820,!cn05823,!cn05825,!cn06065,!cn06140,!cn06394,!cn06532,!cn06545,!cn06633,!cn06649,!cn07075,!cn07099,!cn07100,!cn07140,!cn07152,!cn08352,!cn08361,!cn08364,!cn08419,!cn08448,!cn09100,!cn09662,!cn09962,!cn10155,!cn10197,!cn10657,!cn11677,!cn11692,!cn11704,!cn11765,!cn02514,!cn03203,!cn04029,!cn05039,!cn05295,!cn05877,!cn09627,!cn09858,!cn09977,!cn10113,!cn10626,!cn10908,!cn10963,!cn11217,!cn11661,!cn01225,!cn01483,!cn02494,!cn02721,!cn03729,!cn04056,!cn05587,!cn05814,!cn06284,!cn06373,!cn06809,!cn07105,!cn09693,!cn10697,!cn10913,!cn10921,!cn11202,!cn11466,!cn01236,!cn01242,!cn02550,!cn03027,!cn03246,!cn03298,!cn04093,!cn05335,!cn05346,!cn05508,!cn05535,!cn05555,!cn05589,!cn06531,!cn09702,!cn11515,!cn11729,!cn01158,!cn01174,!cn01213,!cn01506,!cn01974,!cn02736,!cn04025,!cn04061,!cn05827,!cn06131,!cn06570,!cn07046,!cn09146,!cn09681,!cn09892,!cn10189,!cn10702,!cn05572,!cn09198,!cn11492,!cn06585,!cn06825,!cn06836,!cn06882,!cn01515,!cn11691,!cn06883,!cn06884,!cn07565,!cn04067,!cn11679,!cn09916,!cn06563,!cn07080,!cn01474,!cn05803,!cn03219,!cn01271,!cn03250,!cn01441,!cn03494,!cn03243,!cn03770,!cn01199,!cn05306,!cn05870 \
  #   $REPLICA $KPSH
  # dsub -q q_genuser -nl !cn00681 -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # dsub -q q_qingh -nn $num_nodes  -n $work_dir -x "$JOB_NAME"  $REPLICA $KPSH
  # watch -n 1 'djob; tail -n 5 log.out'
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
