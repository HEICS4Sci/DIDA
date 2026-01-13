# export OMP_NUM_THREADS=4
export OMP_NUM_THREADS=8
export I_MPI_DEBUG=5
export I_MPI_PIN_DOMAIN=omp:compact
export KMP_AFFINITY=granularity=fine,compact,1,0
# export I_MPI_PIN_DOMAIN=omp:scatter
# export KMP_AFFINITY=granularity=fine,scatter,1,0
# export OMP_PROC_BIND=close
# export OMP_PLACES=cores

# procs=1
procs=4
# mpirun -n $procs python fengwu_test.py 2>&1 | tee $OMP_NUM_THREADS.log
salloc -p intel --exclusive -N1 -n $procs mpirun -n $procs python fengwu_test.py 2>&1 | tee $OMP_NUM_THREADS.log