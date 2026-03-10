### Notice
1. 修改了x86平台Fuxi 153集合初值路径 /online1/thdida_group/share/fuxi153/，初值均二进制一致
2. Perlin的std_profile只有fengwu的69个数，而Fuxi有70层。开启perlin_seed_perturb会导致NaN
3. Fuxi 9km 153集合成员运行配置：LETKF 128进程（8线程）或者256进程（4线程），线程数可在run.sh中修改
4. Fuxi 9km 153集合带垂直局地化单步1小时以上。无论带不带垂直局地化，第二步后会有NaN：禁用同化+推理无NaN；禁用同化无NaN；

### Platform
目前支持平台
1. x86(青海集群)
2. sw(青岛)
3. kp(深超二期)
平台环境配置、编译&提交脚本、特定代码由sourceme控制

### DIDA精度配置
1. 修改prec_config.inc中的real类型和real类型字节数
2. 目前支持real(8)和real(4)

### Compile

1. 加载环境变量 source xx.souceme
2. 编译DIDA sh compile.sh

### Python Fengwu
1. x86平台模型参数：运行python版前，请将~/share/exptest/路径软链接到test/exptest
ln -s ~/share/exptest test/exptest
ln -s ~/share/fuxi_bell test/fuxi_bell

### Python Fuxi
1. x86平台模型参数：运行python版前，请将路径软链接到test/fuxi_bell
ln -s /home/thdida_group/xw_wangcy/data/wcy/fuxi_bell test/fuxi_bell
sh run.sh fuxi namelists/namelist_online_fuxi.input

### Run
1. 加载环境变量 source xx.souceme
2. 进入执行目录 cd test
3. 配置namelist
4. 运行DIDA sh run.sh <work_dir> <namelist>

### Manual
请查看man.pdf
