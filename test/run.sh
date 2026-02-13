#!/bin/bash

# 检查DIDA_PLATFORM是否定义且非空
source ../check.sh

work_dir=$1
namelist=$2
 
if (( $# == 2)); then
  if [[ -d $work_dir ]]; then
    rm -r $work_dir
  fi
  mkdir $work_dir
  if [[ ! -f "$namelist" ]]; then
    echo '[Error]: namelist.input missing!'
    exit 1
  fi
  nl_file="$work_dir/namelists.input"
  cp $namelist $nl_file
  cp ../build/dida.exe $work_dir/
  
  # 读取 atm_ensemble_total
  atm_ensemble_total=$(grep -i '^[[:space:]]*atm_ensemble_total' "$nl_file" \
    | sed 's/!.*//' \
    | awk -F= '{print $2}' \
    | tr -d '[:space:]')

  # 读取 ai_use_python
  ai_use_python=$(grep -i '^[[:space:]]*ai_use_python' "$nl_file" \
    | sed 's/!.*//' \
    | awk -F= '{print tolower($2)}' \
    | tr -d '[:space:].')

  # 读取 ai_share_process
  ai_share_process=$(grep -i '^[[:space:]]*ai_share_process' "$nl_file" \
    | sed 's/!.*//' \
    | awk -F= '{print tolower($2)}' \
    | tr -d '[:space:].')

  # 读取 da_stride
  da_stride=$(grep -i '^[[:space:]]*da_stride' "$nl_file" \
    | sed 's/!.*//' \
    | awk -F= '{print $2}' \
    | tr -d '[:space:]')

  # 读取 num_lon、num_lat（用于 AI 分辨率匹配）
  num_lon=$(grep -i '^[[:space:]]*num_lon' "$nl_file" \
    | sed 's/!.*//' \
    | awk -F= '{print $2}' \
    | tr -d '[:space:]')
  num_lat=$(grep -i '^[[:space:]]*num_lat' "$nl_file" \
    | sed 's/!.*//' \
    | awk -F= '{print $2}' \
    | tr -d '[:space:]')

  # 根据 da_start_time 与 end_time 计算同化周期数（每 6 小时一周期）
  # 只取第一次匹配，避免 namelist 中多处 end_time 等导致解析错误
  da_start_time=$(grep -m 1 -i '^[[:space:]]*da_start_time' "$nl_file" \
    | sed 's/!.*//' \
    | awk -F= '{print $2}' \
    | tr -d '[:space:]')
  end_time=$(grep -m 1 -i '^[[:space:]]*end_time' "$nl_file" \
    | sed 's/!.*//' \
    | awk -F= '{print $2}' \
    | tr -d '[:space:]')
  # 格式为 2018,1,1,0,0 -> 转为 date 可读
  read sy sm sd sh smin <<< $(echo "$da_start_time" | tr ',' ' ')
  read ey em ed eh emin <<< $(echo "$end_time" | tr ',' ' ')
  start_epoch=$(date -d "${sy}-${sm}-${sd} ${sh}:${smin}" +%s 2>/dev/null || echo 0)
  end_epoch=$(date -d "${ey}-${em}-${ed} ${eh}:${emin}" +%s 2>/dev/null || echo 0)
  diff_h=$(( (end_epoch - start_epoch) / 3600 ))
  num_cycles=$(( diff_h / 6 ))
  if [[ $num_cycles -lt 1 ]]; then num_cycles=1; fi

  # 打印确认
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
  echo "[INFO] num_proc_ai = $num_proc_ai"
  echo "[INFO] num_proc_da = $num_proc_da"
  echo "[INFO] num_proc = $num_proc"
  echo "[INFO] num_lon = $num_lon, num_lat = $num_lat"
  echo "[INFO] num_cycles = $num_cycles (6h per cycle)"
  echo "[INFO] ai_use_python     = $ai_use_python"
  echo "[INFO] ai_share_process  = $ai_share_process"

  py_script=my_test.py
  submit_script=./submit/$DIDA_PLATFORM.sh
  cp $py_script $work_dir/
  cp $submit_script $work_dir/
  cd $work_dir

  export atm_ensemble_total=$atm_ensemble_total
  export ai_use_python=$ai_use_python
  export num_proc_ai=$num_proc_ai
  export num_proc_da=$num_proc_da
  export num_proc=$num_proc
  export py_script=$py_script
  export num_lon=$num_lon
  export num_lat=$num_lat
  export num_cycles=$num_cycles

  if [[ "$DIDA_PLATFORM" == "x86" ]]; then
    export OMP_NUM_THREADS=4
    ntasks_per_node=`expr 64 / $OMP_NUM_THREADS`
    mo_num=`expr $num_proc % $ntasks_per_node`
    if [ $mo_num -gt "0" ]; then
        mo_num=1
    fi
    num_nodes=`expr $num_proc / $ntasks_per_node + $mo_num`
    echo "[INFO] $OMP_NUM_THREADS/proc, $ntasks_per_node procs/node, $num_nodes nodes"

    # sbatch --exclusive -J $work_dir -N $num_nodes -n $num_proc  -p intel --ntasks-per-node=$ntasks_per_node -o log.out -e log.err x86.sh
    sbatch --exclusive -J $work_dir -N $num_nodes -n $num_proc  -p intel_expr --ntasks-per-node=$ntasks_per_node -o log.out -e log.err x86.sh
    watch -n 1 'squeue; tail -n 10 log.out'
  elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
    export OMP_NUM_THREADS=38  # 根据需要设置
    export ntasks_per_node_da=16
    export ntasks_per_node_ai=4
    if [[ "$ai_share_process" == "true" ]]; then
      export num_nodes=$(( (num_proc_da + ntasks_per_node_da - 1) / ntasks_per_node_da ))
      echo "[INFO] $OMP_NUM_THREADS cores/proc"
      echo "[INFO] DA: $ntasks_per_node_da procs/node, $num_nodes nodes"
    else
      export num_nodes_da=$(( (num_proc_da + ntasks_per_node_da - 1) / ntasks_per_node_da ))
      export num_nodes_ai=$(( (num_proc_ai + ntasks_per_node_ai - 1) / ntasks_per_node_ai ))
      export num_nodes=$((num_nodes_da + num_nodes_ai))
      echo "[INFO] $OMP_NUM_THREADS cores/proc"
      echo "[INFO] DA: $ntasks_per_node_da procs/node, $num_nodes_da nodes"
      echo "[INFO] AI: $ntasks_per_node_ai procs/node, $num_nodes_ai nodes"
    fi   
    dsub -q q_eapphp -nn $num_nodes --replica $num_nodes -n $work_dir -x job -o log.out -e log.err \
      -nl !cn04057,!cn03986,!cn03963,!cn09628,!cn05357,!cn08348,!cn05602,!cn05530,!cn07065,!cn08412,!cn02030,!cn02013,!cn08354,!cn03062,!cn08396,!cn10690,!cn01231,!cn01415,!cn01446,!cn01486,!cn01501,!cn01508,!cn01531,!cn01939,!cn02009,!cn02021,!cn02027,!cn02527,!cn02724,!cn02777,!cn03489,!cn03530,!cn03722,!cn03727,!cn03823,!cn03831,!cn03987,!cn04092,!cn04747,!cn04750,!cn04769,!cn04840,!cn04857,!cn05096,!cn05252,!cn05835,!cn05839,!cn06053,!cn06092,!cn06107,!cn06138,!cn06308,!cn06374,!cn06617,!cn06804,!cn07103,!cn07594,!cn07611,!cn08369,!cn09724,!cn09927,!cn09955,!cn10141,!cn10162,!cn10188,!cn10237,!cn10724,!cn11148,!cn11163,!cn11419,!cn11674,!cn11707,!cn11710,!cn09192,!cn07408,!cn02542,!cn01162,!cn01210,!cn01253,!cn01444,!cn01477,!cn01525,!cn01944,!cn01951,!cn02044,!cn02447,!cn02449,!cn02490,!cn02492,!cn02773,!cn02981,!cn03311,!cn03520,!cn03776,!cn03795,!cn03811,!cn03824,!cn03993,!cn04003,!cn04012,!cn04066,!cn04091,!cn04497,!cn04548,!cn04581,!cn04749,!cn04764,!cn05010,!cn05025,!cn05084,!cn05258,!cn05274,!cn05291,!cn05337,!cn05363,!cn05548,!cn05557,!cn05866,!cn06031,!cn06305,!cn06354,!cn06574,!cn06590,!cn06604,!cn06641,!cn06896,!cn07402,!cn07604,!cn07629,!cn08433,!cn09187,!cn09687,!cn09863,!cn10180,!cn10181,!cn10196,!cn10216,!cn10687,!cn10891,!cn10896,!cn10937,!cn11007,!cn11137,!cn11159,!cn11195,!cn11236,!cn11454,!cn11651,!cn11667,!cn11763,!cn01176,!cn01195,!cn01200,!cn01241,!cn01255,!cn01413,!cn01432,!cn01439,!cn01480,!cn01942,!cn02468,!cn02470,!cn02506,!cn02519,!cn02534,!cn02701,!cn02709,!cn02733,!cn02746,!cn02797,!cn02949,!cn02989,!cn03001,!cn03021,!cn03046,!cn03048,!cn03058,!cn03267,!cn03287,!cn03465,!cn03467,!cn03472,!cn03481,!cn03526,!cn03529,!cn03539,!cn03731,!cn03743,!cn03768,!cn03828,!cn04031,!cn04063,!cn04526,!cn04532,!cn04536,!cn04539,!cn04582,!cn04761,!cn04787,!cn04825,!cn04834,!cn05006,!cn05052,!cn05053,!cn05078,!cn05102,!cn05253,!cn05257,!cn05280,!cn05331,!cn05366,!cn05540,!cn05621,!cn05820,!cn05823,!cn05825,!cn06065,!cn06140,!cn06394,!cn06532,!cn06545,!cn06633,!cn06649,!cn07075,!cn07099,!cn07100,!cn07140,!cn07152,!cn08352,!cn08361,!cn08364,!cn08419,!cn08448,!cn09100,!cn09662,!cn09962,!cn10155,!cn10197,!cn10657,!cn11677,!cn11692,!cn11704,!cn11765,!cn02514,!cn03203,!cn04029,!cn05039,!cn05295,!cn05877,!cn09627,!cn09858,!cn09977,!cn10113,!cn10626,!cn10908,!cn10963,!cn11217,!cn11661,!cn01225,!cn01483,!cn02494,!cn02721,!cn03729,!cn04056,!cn05587,!cn05814,!cn06284,!cn06373,!cn06809,!cn07105,!cn09693,!cn10697,!cn10913,!cn10921,!cn11202,!cn11466,!cn01236,!cn01242,!cn02550,!cn03027,!cn03246,!cn03298,!cn04093,!cn05335,!cn05346,!cn05508,!cn05535,!cn05555,!cn05589,!cn06531,!cn09702,!cn11515,!cn11729,!cn01158,!cn01174,!cn01213,!cn01506,!cn01974,!cn02736,!cn04025,!cn04061,!cn05827,!cn06131,!cn06570,!cn07046,!cn09146,!cn09681,!cn09892,!cn10189,!cn10702,!cn05572,!cn09198,!cn11492,!cn06585,!cn06825,!cn06836,!cn06882,!cn01515,!cn11691,!cn06883,!cn06884,!cn07565,!cn04067,!cn11679,!cn09916,!cn06563,!cn07080,!cn01474,!cn05803,!cn03219,!cn01271,!cn03250,!cn01441,!cn03494,!cn03243,!cn03770,!cn01199,!cn05306,!cn05870 \
      ./kp.sh
    # dsub -q q_genuser -nn $num_nodes --replica $num_nodes -n $work_dir -x job -o log.out -e log.err ./kp.sh
    # dsub -q q_qingh -nn $num_nodes --replica $num_nodes -n $work_dir -x job -o log.out -e log.err ./kp.sh
    watch -n 1 'djob; tail -n 5 log.out'
  elif [[ "$DIDA_PLATFORM" == "sw" ]]; then
    cd $work_dir
    if [[ "$ai_use_python" == "true" ]]; then
      echo '[Error]: SW has no support for ai_use_python. Please change ai_use_python to .false.!'
      exit 1
    else
      bsub -J $work_dir -p -o $work_dir.log -q q_share -share_size 15000 -host_stack 4096 -cache_size 0 -cgsp 64 -mpecg 1 -b -n $num_proc -exclu ./dida.exe namelists.input
      cd ..
    fi
  else
    echo "Unknown DIDA_PLATFORM: $DIDA_PLATFORM"
    exit 1
  fi
else
  echo '[Error]: Input error!'
  echo '[Usage]: ./run.sh <work_dir> <namelist>'
  exit 1
fi
