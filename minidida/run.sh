#!/bin/bash

num_proc_da=128 # fortran进程数
num_proc_ai=16 # python进程数

# 检查DIDA_PLATFORM是否定义且非空
source ./check.sh

cp ./build/minidida.exe ./minidida.exe

ai_use_python=true
ai_share_process=false

echo "[INFO] num_proc_ai = $num_proc_ai"
echo "[INFO] num_proc_da = $num_proc_da"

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
  py_script=my_test.py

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
  echo "[INFO] $OMP_NUM_THREADS cores/proc, $ntasks_per_node procs/node, $node_num nodes"

  ulimit -s unlimited
  ulimit -c unlimited
  if [[ "$ai_use_python" == "true" ]]; then
    salloc --exclusive -J minidida -N $node_num -n $num_proc  -p intel --ntasks-per-node=$ntasks_per_node  mpirun -n $num_proc_da  ./minidida.exe $num_proc_da : -n $num_proc_ai  /online1/thdida_group/share/miniconda3/envs/dida26/bin/python ./$py_script $num_proc_da 2>&1 | tee -a log.out
  else
    salloc --exclusive -J minidida -N $node_num -n $num_proc  -p intel --ntasks-per-node=$ntasks_per_node  mpirun -n $num_proc  ./minidida.exe ./namelists.input 2>&1 | tee -a log.out
  fi
elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
  py_script=my_test.py
  submit_script=dsub.sh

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
  echo "[INFO] $OMP_NUM_THREADS/proc, $ntasks_per_node procs/node, $node_num nodes"
  export ai_use_python=$ai_use_python
  export num_proc_ai=$num_proc_ai
  export num_proc_da=$num_proc_da
  export num_proc=$num_proc
  export py_script=$py_script
  # dsub -q q_genuser -nn $node_num -rpn $ntasks_per_node -n minidida -x job -o log.out -e log.err ./$submit_script
  dsub -q q_qingh -nn $node_num -rpn $ntasks_per_node -n minidida -x job -o log.out -e log.err ./$submit_script
else
  echo "Unknown DIDA_PLATFORM: $DIDA_PLATFORM"
  exit 1
fi
