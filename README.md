### Compile

source souceme.xx
sh compile.sh

### Python Env
1. 加载mpi编译器
2. conda env create -f env.yaml -y
3. conda activate didaenv

### Run

cd test
sh run.sh <work_dir> <process_fortran> <process_python>