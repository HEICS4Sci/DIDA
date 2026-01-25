### Manual
请查看man.pdf

### Platform
目前支持平台
1. x86青海集群
2. sw
3. kp

### DIDA精度配置
1. 修改prec_config.inc中的real类型和real类型字节数
2. 目前支持real(8)和real(4)

### Compile

1. 加载环境变量 source xx.souceme
2. 编译DIDA sh compile.sh

### Python Fengwu
1. x86平台 conda activate dida26

### Run
1. 加载环境变量 source xx.souceme
2. 进入执行目录 cd test
3. 配置namelist,python版本需要修改my_test.py的集合数和同化周期数
4. 运行DIDA sh run.sh <work_dir> <namelist>