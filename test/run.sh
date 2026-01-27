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

  # 打印确认
  num_proc_ai=$atm_ensemble_total
  num_proc_da=$da_stride
  echo "[INFO] atm_ensemble_total = $atm_ensemble_total"
  echo "[INFO] num_proc_ai = $num_proc_ai"
  echo "[INFO] num_proc_da = $num_proc_da"
  echo "[INFO] ai_use_python     = $ai_use_python"
  echo "[INFO] ai_share_process  = $ai_share_process"

  if [[ "$ai_use_python" == "true" ]]; then
    num_proc=`expr $num_proc_ai + $num_proc_da`
  else
    if [[ "$ai_share_process" == "true" ]]; then
      num_proc=$num_proc_da
    else
      num_proc=`expr $num_proc_ai + $num_proc_da`
    fi
  fi
  
  py_script=my_test.py
  submit_script=./submit/$DIDA_PLATFORM.sh
  cp $py_script $work_dir/
  cp $submit_script $work_dir/
  cd $work_dir

  export ai_use_python=$ai_use_python
  export num_proc_ai=$num_proc_ai
  export num_proc_da=$num_proc_da
  export num_proc=$num_proc
  export py_script=$py_script

  if [[ "$DIDA_PLATFORM" == "x86" ]]; then
    export OMP_NUM_THREADS=4
    ntasks_per_node=`expr 64 / $OMP_NUM_THREADS`
    mo_num=`expr $num_proc % $ntasks_per_node`
    if [ $mo_num -gt "0" ]; then
        mo_num=1
    fi
    num_nodes=`expr $num_proc / $ntasks_per_node + $mo_num`
    echo "[INFO] $OMP_NUM_THREADS/proc, $ntasks_per_node procs/node, $num_nodes nodes"

    sbatch --exclusive -J $work_dir -N $num_nodes -n $num_proc  -p intel --ntasks-per-node=$ntasks_per_node -o log.out -e log.err x86.sh
    watch -n 1 'squeue; tail -n 20 log.out'
  elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
    export OMP_NUM_THREADS=38  # 根据需要设置
    export ntasks_per_node_da=16
    export ntasks_per_node_ai=4
    export num_nodes_da=$(( (num_proc_da + ntasks_per_node_da - 1) / ntasks_per_node_da ))
    export num_nodes_ai=$(( (num_proc_ai + ntasks_per_node_ai - 1) / ntasks_per_node_ai ))
    export num_nodes=$((num_nodes_da + num_nodes_ai))
    echo "[INFO] $OMP_NUM_THREADS cores/proc"
    echo "[INFO] DA: $ntasks_per_node_da procs/node, $num_nodes_da nodes"
    echo "[INFO] AI: $ntasks_per_node_ai procs/node, $num_nodes_ai nodes"

    # dsub -q q_eapp -nn $num_nodes --replica $num_nodes -n $work_dir -x job -o log.out -e log.err ./kp.sh
    dsub -q q_genuser -nn $num_nodes --replica $num_nodes -n $work_dir -x job -o log.out -e log.err ./kp.sh
    # dsub -q q_qingh -nn $num_nodes --replica $num_nodes -n $work_dir -x job -o log.out -e log.err ./kp.sh
    watch -n 1 'djob; tail -n 30 log.out'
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
  echo '[Error]: Input missing!'
  echo '[Usage]: ./run.sh <work_dir> <namelist>'
  exit 1
fi
