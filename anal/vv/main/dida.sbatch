#!/bin/bash
#SBATCH -J python
#SBATCH -o dida.out
#SBATCH -p cnCPU
#SBATCH --exclusive
#SBATCH --exclusive

procs=$1
pic_path=$2

module purge;
module load compilers/intel/psxe_2020_u4.all basekits/zlib/1.2.11-psxe_2020_u4 basekits/szip/2.1.1-psxe_2020_u4 basekits/curl/7.79.1-psxe_2020_u4 basekits/hdf5/1.12.1-psxe_2020_u4_mpi basekits/netcdf_c/4.8.1-psxe_2020_u4_mpi basekits/netcdf_f/4.5.3-psxe_2020_u4_mpi compilers/cmake/3.21.4
export FI_PROVIDER="^ofi_rxm"
ulimit -s unlimited
ulimit -c unlimited

#export I_MPI_DEBUG=40
#export FI_PROVIDER="verbs;ofi_rxm"

#source /apps/compilers/intel/psxe/2020/u4/parallel_studio_xe_2020/psxevars.sh intel64
mpirun -n $procs /home/xuewei/ddn/3rdParty/anaconda3/bin/python3.7 consumer-level-nc-update-corun.py ../$pic_path ../namelist/initial_for_obstat.input 1234
