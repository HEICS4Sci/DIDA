### Fortran程序LETKF编译

1. 加载环境变量 source kp.souceme (可能得换一下module路径)
2. 编译DIDA sh compile.sh

### Python程序Fengwu所需环境
1. mpi4py==3.1.5
2. numpy==1.23.5

### 运行
1. 加载环境变量 source kp.souceme
2. 在run.sh中修改Fortran程序进程数，num_proc_da
3. 修改dsub.sh的python解释器路径
3. sh run.sh