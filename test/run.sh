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
  
  if [[ "$DIDA_PLATFORM" == "x86" ]]; then
    #export I_MPI_PMI_LIBRARY=/rmprog/slurm/v21.08.5/lib/libpmi.so
    py_script=my_test.py
    cp $py_script $work_dir/
    cd $work_dir

    export OMP_NUM_THREADS=4
    export I_MPI_DEBUG=5
    export I_MPI_PIN_DOMAIN=omp:compact
    export KMP_AFFINITY=granularity=fine,compact,1,0
    ntasks_per_node=`expr 64 / $OMP_NUM_THREADS`
    mo_num=`expr $num_proc % $ntasks_per_node`
    if [ $mo_num -gt "0" ]; then
        mo_num=1
    fi
    node_num=`expr $num_proc / $ntasks_per_node + $mo_num`
    echo "[INFO] $OMP_NUM_THREADS/proc, $ntasks_per_node procs/node, $node_num nodes"

    ulimit -s unlimited
    ulimit -c unlimited
    if [[ "$ai_use_python" == "true" ]]; then
      salloc --exclusive -J $work_dir -N $node_num -n $num_proc  -p intel --ntasks-per-node=$ntasks_per_node  mpirun -n $num_proc_da  ./dida.exe ./namelists.input : -n $num_proc_ai  /online1/thdida_group/share/miniconda3/envs/dida26/bin/python ./$py_script $num_proc_da 2>&1 | tee -a log.out
      # salloc -J $work_dir -N $node_num -n $num_proc  -p intel --ntasks-per-node=$ntasks_per_node  mpirun -n $num_proc_da  ./dida.exe ./namelists.input : -n $num_proc_ai  /online1/thdida_group/share/miniconda3/envs/dida26/bin/python ./$py_script $num_proc_da 2>&1 | tee -a log.out
    else
      salloc --exclusive -J $work_dir -N $node_num -n $num_proc  -p intel --ntasks-per-node=$ntasks_per_node  mpirun -n $num_proc  ./dida.exe ./namelists.input 2>&1 | tee -a log.out
    fi
  elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
    py_script=my_test.py
    submit_script=dsub.sh
    cp $py_script $work_dir/
    cp $submit_script $work_dir/
    cd $work_dir

    export OMP_NUM_THREADS=38  # 根据需要设置
    # export OMP_NUM_THREADS=1  # 根据需要设置
    export OMP_PROC_BIND=close
    export OMP_PLACES=cores
    export OMP_MAX_ACTIVE_LEVELS=1
    export OMP_DYNAMIC=false
    export OMP_SCHEDULE=static
    export OMP_DISPLAY_AFFINITY=FALSE

    # export OMPI_MCA_rmaps_base_mapping_policy=numa      # 映射策略按 NUMA 节点
    # export OMPI_MCA_rmaps_base_ppr=1                    # 每个 NUMA 节点一个进程
    # export OMPI_MCA_hwloc_base_binding_policy=numa      # 绑定到 NUMA 节点
    export OMPI_MCA_rmaps_base_display_map=0            # 打印绑定信息

    # ntasks_per_node=`expr 608 / 38`
    ntasks_per_node=`expr 608 / $OMP_NUM_THREADS`
    mo_num=`expr $num_proc % $ntasks_per_node`
    if [ $mo_num -gt "0" ]; then
        mo_num=1
    fi
    node_num=`expr $num_proc / $ntasks_per_node + $mo_num`
    echo "[INFO] $OMP_NUM_THREADS cores/proc, $ntasks_per_node procs/node, $node_num nodes"
    export ai_use_python=$ai_use_python
    export num_proc_ai=$num_proc_ai
    export num_proc_da=$num_proc_da
    export num_proc=$num_proc
    export py_script=$py_script
    dsub -q q_genuser -nn $node_num -rpn $ntasks_per_node -n $work_dir -x job -o log.out -e log.err ./$submit_script
    # dsub -q q_qingh -nn $node_num -rpn $ntasks_per_node -n $work_dir -x job -o log.out -e log.err ./$submit_script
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
