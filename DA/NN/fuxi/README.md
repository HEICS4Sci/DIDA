# 编译
使用cmake编译，编译选项包括：
- `-DFUXI_VERBOSE`：默认`OFF`，开启时输出详细运行信息并且导出中间结果到`test_output`路径
- `-DFUXI_PERFTEST`：默认`ON`，开启时输出关键步骤的耗时
- `-DFUXI_OPTIMIZE`：默认`ON`，开启时启用`-O3`优化

# 依赖路径
项目运行依赖的文件包括：
- 模型参数，均为.bin形式，文件结构为：
```
- model
    - weights
        - xxx.bin
    - weights_f32
        - xxx.bin
```
- 模型输入和常数等数据，均为.bin形式

# 接口
```
FuxiInitBundle fuxi_init(std::string ckpt_path, std::string mean_path, std::string std_path, std::string channel_mask_path, std::string const_path, std::string forcing_path, std::string precision);
void fuxi_run(FuxiInitBundle &bundle, std::string forecast_time, int iternum, std::vector<char> &received_input, std::vector<char> &sending_output);
```
- 路径：`ckpt_path`为上一节“模型参数”中的`model`目录路径，其他均为`.bin`路径
- bundle：直接将fuxi_init的返回值传递给fuxi_run即可。如果多轮推理，fuxi_run会修改bundle内部的成员，再次传递即可
- `forecast_time`/`iternum`：实际推理时间为`forecast_time + 6h * iternum`

# oneDNN库配置
oneDNN库使用CMake install的3.8.2版本，应置于项目路径下的3rdparty/onednn中
从新环境上编译oneDNN的方法：
```
# 克隆仓库
git clone https://github.com/oneapi-src/oneDNN.git
cd oneDNN
# 切换到你指定的 v3.8.2 版本
git checkout v3.8.2

# 1. 创建并进入构建目录
mkdir build && cd build

# 2. 配置 CMake
# -DCMAKE_INSTALL_PREFIX: 指定安装位置（建议指向你项目里的 3rdparty/onednn）
# -DDNNL_BUILD_TESTS/EXAMPLES: 关闭测试和示例以加快速度 
# -DDNNL_CPU_RUNTIME: 明确指定使用 OpenMP (由于你在做 CPU 优化) 
cmake .. \
    -DCMAKE_INSTALL_PREFIX=../../3rdparty/onednn \
    -DDNNL_BUILD_TESTS=OFF \
    -DDNNL_BUILD_EXAMPLES=OFF \
    -DDNNL_CPU_RUNTIME=OMP \
    -DCMAKE_BUILD_TYPE=Release

# 3. 执行编译 (使用所有 CPU 核心)
make -j$(nproc)

# 4. 执行安装
# 这会将头文件和 .so 自动整理到你指定的 ../../3rdparty/onednn 目录下
make install
```
同时需要注意，CMakeLists.txt第53行和59行视环境不同可能需要把lib64改为lib