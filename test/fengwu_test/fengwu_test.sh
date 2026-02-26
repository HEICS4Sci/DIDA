export OMP_NUM_THREADS=4
export I_MPI_DEBUG=5
export I_MPI_PIN_DOMAIN=omp:compact
export KMP_AFFINITY=granularity=fine,compact,1,0
# export I_MPI_PIN_DOMAIN=omp:scatter
# export KMP_AFFINITY=granularity=fine,scatter,1,0
# export OMP_PROC_BIND=close
# export OMP_PLACES=cores

export LD_LIBRARY_PATH=/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/mpi/2021.13/opt/mpi/libfabric/lib:$LD_LIBRARY_PATH

procs=8
# salloc -p intel_expr --exclusive -N1 -n $procs mpirun -n $procs /online1/thdida_group/share/miniconda3/envs/dida26/bin/python fengwu_test.py --no_mpi --runs 3 2>&1 | tee $OMP_NUM_THREADS.log
salloc -p intel_expr --exclusive -N1 -n $procs mpirun -n $procs /online1/thdida_group/share/miniconda3/envs/dida26/bin/python fengwu_test.py --runs 3 2>&1 | tee $OMP_NUM_THREADS.log