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
