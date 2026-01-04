#!/bin/bash

# 检查DIDA_PLATFORM是否定义且非空
source ../check.sh

work_dir=$1
namelist=$2
proc_num_f=$3
proc_num_p=$4

proc_num=`expr $proc_num_f + $proc_num_p`

if (( $# > 2)); then
  if [[ -d $work_dir ]]; then
    rm -r $work_dir
  fi
  mkdir $work_dir
  if [[ ! -f "$namelist" ]]; then
    echo '[Error]: namelist.input missing!'
    exit 1
  fi
  cp $namelist $work_dir/namelists.input
  cp ../build/dida.exe $work_dir/
  
  if [[ "$DIDA_PLATFORM" == "x86" ]]; then
    #export I_MPI_PMI_LIBRARY=/rmprog/slurm/v21.08.5/lib/libpmi.so
    py_script=my_test.py
    cp $py_script $work_dir/
    cd $work_dir
    ntasks_per_node=16
    mo_num=`expr $proc_num % $ntasks_per_node`
    if [ $mo_num -gt "0" ]; then
        mo_num=1
    fi
    node_num=`expr $proc_num / $ntasks_per_node + $mo_num`
    ulimit -s unlimited
    ulimit -c unlimited
    salloc --exclusive -J $work_dir -N $node_num -n $proc_num  -p intel --ntasks-per-node=$ntasks_per_node  mpirun -n $proc_num_f  ./dida.exe ./namelists.input : -n $proc_num_p  ~/data/jxt/fengwu-env/bin/python3.10 ./$py_script $proc_num_f | tee -a log.out
  elif [[ "$DIDA_PLATFORM" == "sw" ]]; then
    cd $work_dir
    bsub -J $work_dir -p -o $work_dir.log -q q_share -share_size 15000 -host_stack 4096 -cache_size 0 -cgsp 64 -mpecg 1 -b -n $proc_num -exclu ./dida.exe namelists.input
    cd ..
    #bsub -I -q q_test_ss -share_size 15000 -host_stack 1024 -n $3 -cgsp 64 -b ../../build/dida.exe $namelist
    #bsub -J $1 -p -o $1.log -q q_swthhpca -share_size 15000 -host_stack 4096 -cache_size 0 -cgsp 64 -mpecg 1 -b -n $3 -exclu ../../build/dida.exe namelists.input
    #bsub -J $1 -p -o $1.log -q q_swthhpca -share_size 15000 -host_stack 4096 -cache_size 0 -cgsp 64 -mpecg 1 -b -n $3 -exclu ../../build/dida.exe namelists.input
    #bsub -I -J $1 -p -o -q q_test_thhpca -share_size 15000 -host_stack 1024 -cgsp 64 -b -n $3 -exclu ../../build/dida.exe $namelist
  else
    echo "Unknown DIDA_PLATFORM: $DIDA_PLATFORM"
    exit 1
  fi
else
  echo '[Error]: Input missing!'
  echo '[Usage]: ./run.sh <work_dir> <process_fortran> <process_python>'
  exit 1
fi
