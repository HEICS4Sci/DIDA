---
name: dida
description: Compile, configure, run, and debug the DIDA parallel data assimilation system. Use when working with DIDA compilation, namelist configuration, job submission, MPI process layout, or interpreting DIDA execution logs.
---

# DIDA 项目操作指南

## 项目简介

DIDA 是一个 MPI 并行数据同化系统，包含两个子组件：
- **DA (Data Assimilation)**: LETKF 数据同化
- **NN (Neural Network)**: 神经网络推理

DA 和 NN 作为不同的 MPI 进程组运行，通过 `grid_transfer` 进行数据交换。

## 编译

```bash
cd DIDA
source kp.sourceme          # 加载环境（设置 DIDA_PLATFORM=kp）
sh compile.sh               # 增量编译；如需全量：rm -rf build && sh compile.sh
```

- 产物：`DIDA/build/dida.exe`
- 编译器：`mpicc` / `mpicxx` / `mpifort`（BiSheng），Fortran 开启 `-fopenmp`
- CMake 参数：`cmake .. -DDIDA_PLATFORM=kp`
- `compile.sh` 会自动判断 build/ 是否存在，存在则增量编译

### 编译成功标志

```
dida.exe created!
```

## 配置文件 (namelist)

标准测试配置：`test/namelists/c1-m16-l128.input`

### 关键参数

| 参数 | 含义 | 示例值 |
|------|------|--------|
| `atm_ensemble_total` | NN 进程数 | 16 |
| `da_stride` | DA 进程数 | 128 |
| `ai_use_python` | 是否用 Python 运行 NN | `.false.` |
| `ai_share_process` | DA/NN 是否共享进程 | `.false.` |

总进程数计算：
- `ai_use_python=false` 且 `ai_share_process=false` → `num_proc = da_stride + atm_ensemble_total`
- `ai_share_process=true` → `num_proc = da_stride`

### 进程-节点布局（Kunpeng 配置）

| 组件 | 每节点进程数 | 进程数 | 节点数 |
|------|------------|--------|--------|
| DA | 16 | 128 | 8 |
| NN | 4 | 16 | 4 |
| **合计** | | **144** | **12** |

每个 MPI 进程使用 38 个 OpenMP 线程（`OMP_NUM_THREADS=38`）。

## 运行

### 标准流程

```bash
cd DIDA/test
source ../kp.sourceme
sh run.sh <work_dir> <namelist>
# 例如：
sh run.sh tmp.m16 namelists/c1-m16-l128.input
```

`run.sh` 的工作流程：
1. 解析 namelist 中的 `atm_ensemble_total`、`da_stride`、`ai_use_python`、`ai_share_process`
2. 计算进程数和节点数
3. 创建工作目录，拷贝 `dida.exe`、namelist、提交脚本
4. 调用 `dsub` 提交到计算节点

### 提交命令

```bash
dsub -q q_ky_perf1 -nn $num_nodes --replica $num_nodes \
  -n $work_dir -x job --mpi hmpi -R "cpu=38" \
  -oo log.out -eo log.err ./kp.sh
```

### 作业脚本 (kp.sh) 关键功能

1. 设置 OpenMP 环境（`OMP_NUM_THREADS=38`, `OMP_PROC_BIND=close`, `OMP_PLACES=cores`）
2. 从 `$CCS_ALLOC_FILE` 读取分配的节点
3. 生成 rankfile 实现 DA/NN 分组的精细 NUMA 绑定
4. 配置 UCX 网络参数
5. 用 `mpirun --rankfile` 启动 dida.exe

## 执行流程与日志

### 正常执行阶段

```
BEGIN: DIDA Program                    ← 程序启动，读 namelist
BEGIN/END: init_coupler_config         ← 解析 DA/NN 配置
BEGIN/END: init_coupler                ← MPI_Comm_split 创建子通信域
BEGIN: init_da_parallel                ← DA 进程初始化（128 个）
BEGIN/END: init_da_coupler             ← DA↔NN 耦合器初始化
BEGIN: dafatm_coupling                 ← 主计算阶段
  grid_transfer naive DA->NN, Cycle N  ← DA→NN 数据交换
  grid_transfer NN->DA, Cycle N        ← NN→DA 数据交换
END: dafatm_coupling                   ← 计算完成
END: DIDA Program
DIDA elapsed time (s): XXX             ← 总耗时（MPI_Init 后到 MPI_Finalize 前）
```

### 成功标志

log.out 中出现以下内容表示运行成功：
- `END: DIDA Program`
- `DIDA elapsed time (s): XXX`
- 多个 `END: dafatm_coupling`

### log.err 中的正常内容

- SSH banner / known_hosts 警告 → 正常，忽略
- `[MPI Sampler]` 开头的消息 → PerFlow 采样器（如果启用了的话）

### 常见异常

| log 中的关键字 | 含义 | 处理 |
|---------------|------|------|
| `UCX WARN UCP send request timeout` | UCX 通信超时 | 可能是信号干扰或节点问题，观察是否恢复 |
| `SDMA ERROR` | SDMA 硬件通信故障 | 排除该节点重跑 |
| 卡在 `init_da_coupler` 不动 | 初始化阶段通信卡死 | `dkill` 后排除节点重提 |
| 卡在 `grid_transfer` 不动 | 数据交换阶段通信卡死 | 检查是否有信号干扰或节点故障 |

## 计时说明

DIDA 内置 `MPI_Wtime()` 计时器：
- `t0` 在 `MPI_Init` 之后立即记录
- `t1` 在 `MPI_Finalize` 之前记录
- 输出的 `DIDA elapsed time` 已排除 MPI 启动开销

集群运行时间波动较大（同样配置可能 100s~250s），对比性能时应使用 DIDA 内置计时器，不要用 wallclock。

## 生成 Namelist 文件

批量生成 namelist 时使用 `test/namelists/<子目录>/gen.py`，基于同目录下的模板文件修改。

### 参数对应关系

| namelist 参数 | 含义 | 说明 |
|---|---|---|
| `atm_ensemble_total` | NN (集合) 进程数 | 同时修改 `svr_ensemble` 和 `member_total` |
| `atm_stride` / `da_group` / `da_stride` | LETKF 进程数 | 三者相同 |
| `da_px` / `da_py` | 笛卡尔进程网格 | px=经度方向, py=纬度方向, px*py=LETKF进程数 |
| `perlin_member_counts` | Perlin 扰动分配 | 长度 153 的数组，仅前 50 个元素有值，数组和 = 集合数 |

### perlin_member_counts 计算规则

- 数组长度固定 153（= `num_members_files`）
- 仅前 50 个元素分配值：`base = ens // 50`, 余数 `r = ens % 50` 分给前 r 个
- 后 103 个元素为 0
- 数组总和必须等于集合成员数

### 使用示例

```bash
cd test/namelists/perf-test
python gen.py              # 生成所有配置
python gen.py 200 850      # 只生成指定集合数
```

### 新增配置

在 `gen.py` 的 `CONFIGS` 列表中添加 `(ensemble, letkf_procs, px, py)` 元组即可。

## 目录结构

```
DIDA/
├── kp.sourceme              # 环境加载脚本
├── compile.sh               # 编译脚本
├── check.sh                 # 检查 DIDA_PLATFORM 是否设置
├── DRIVE/dida_drive.F90     # 主程序入口
├── DA/                      # 数据同化模块
├── build/                   # 编译输出（dida.exe）
└── test/
    ├── run.sh               # 标准提交脚本
    ├── namelists/            # 配置文件
    │   └── c1-m16-l128.input
    └── submit/
        └── kp.sh            # 计算节点作业脚本
```
