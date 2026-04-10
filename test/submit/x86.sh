#!/bin/sh
# export I_MPI_DEBUG=5
export I_MPI_PIN_DOMAIN=omp:compact
export KMP_AFFINITY=granularity=fine,compact,1,0

export LD_LIBRARY_PATH=/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/mpi/2021.13/opt/mpi/libfabric/lib:$LD_LIBRARY_PATH

ulimit -s unlimited
ulimit -c unlimited

if [[ "$ai_use_python" == "true" ]]; then
    cmd="mpirun -n $num_proc_da  ./dida.exe ./namelists.input : -n $num_proc_ai  /online1/thdida_group/share/miniconda3/envs/dida26new/bin/python ./$py_script \"$namelist_path\""
    # cmd="mpirun -n $num_proc_da  /usr/bin/time -v ./dida.exe ./namelists.input : -n $num_proc_ai  /online1/thdida_group/share/miniconda3/envs/dida26new/bin/python ./$py_script \"$namelist_path\""
else
    cmd="mpirun -n $num_proc  ./dida.exe ./namelists.input"
    # cmd="mpirun -n $num_proc  /usr/bin/time -v ./dida.exe ./namelists.input"
fi

echo $cmd
echo "=== MPI launch at $(date '+%Y-%m-%d %H:%M:%S.%N') ==="
eval $cmd