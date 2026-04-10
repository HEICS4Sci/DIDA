#!/bin/bash
#SBATCH --job-name=ai_fuxi_9km
#SBATCH --partition=intel
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --exclusive
#SBATCH --output=/home/thdida_group/zhouyx/data/DIDA/test/ai_models_test/ai_models_test_fuxi_9km_16t_%j.log
#SBATCH --error=/home/thdida_group/zhouyx/data/DIDA/test/ai_models_test/ai_models_test_fuxi_9km_16t_%j.log
# 自动生成，运行：/online1/thdida_group/share/miniconda3/envs/dida26new/bin/python ai_models_test.py --model fuxi --resolution 9km --runs 3
export OMP_NUM_THREADS=16
export I_MPI_DEBUG=5
export I_MPI_PIN_DOMAIN=omp:compact
export KMP_AFFINITY=granularity=fine,compact,1,0
export LD_LIBRARY_PATH=/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/mpi/2021.13/opt/mpi/libfabric/lib:/apps/support/intel_spr_rocky8.9/pnetcdf/1.12.2/intel2024.2_impi2024.2/lib:/apps/support/intel_spr_rocky8.9/netcdf/4.9.2/intel2024.2_impi2024.2/lib:/lib64:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/tbb/2021.13/env/../lib/intel64/gcc4.8:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/mpi/2021.13/opt/mpi/libfabric/lib:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/mpi/2021.13/lib:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/mkl/2024.2/lib:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/ippcp/2021.12/lib/:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/ipp/2021.12/lib:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/dpl/2022.6/lib:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/dnnl/2024.2/lib:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/debugger/2024.2/opt/debugger/lib:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/dal/2024.5/lib:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/compiler/2024.2/opt/compiler/lib:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/compiler/2024.2/lib:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/ccl/2021.13/lib/:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/tbb/2021.10.0/env/../lib/intel64/gcc4.8:/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/mkl/2024.2.0/lib/intel64
cd "/home/thdida_group/zhouyx/data/DIDA/test/ai_models_test"
mpirun -n 4 "/online1/thdida_group/share/miniconda3/envs/dida26new/bin/python" ai_models_test.py --model fuxi --resolution 9km --runs 3
