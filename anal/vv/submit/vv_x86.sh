#!/bin/bash
# 节点数、总进程数由 run.py 在 sbatch 时传入；固定：每节点 16 进程，每进程 4 线程
#SBATCH --job-name=dida_vv
#SBATCH --output=log.out
#SBATCH --error=log.err

ulimit -s unlimited
ulimit -c unlimited

# 固定：4 线程/进程，绑核
export OMP_NUM_THREADS=4
export OMP_PROC_BIND=close
export OMP_PLACES=cores

# run.py 通过 --export=ALL 传入绝对路径，此处仅作默认值（手动画试时用）
: "${vv_script:=vv_nc.py}"
: "${vv_output_path:=output}"
: "${vv_namelist_path:=namelist/initial_for_obstat.input}"
: "${vv_num_proc:=16}"

mpirun -n "${vv_num_proc}" /online1/thdida_group/share/miniconda3/envs/didavv/bin/python \
    "${vv_script}" "${vv_output_path}" "${vv_namelist_path}" 1234
