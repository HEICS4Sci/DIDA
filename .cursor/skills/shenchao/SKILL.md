---
name: shenchao
description: Operate the Shenchao HPC cluster with Kunpeng 920F ARM nodes. Use when submitting jobs via dsub, compiling with BiSheng/hmpi, debugging MPI on login nodes, or managing compute node resources on this cluster.
---

# Shenchao Kunpeng Cluster 操作指南

## 集群概况

- **硬件**: 鲲鹏 920F ARM (aarch64), Linux 5.10.0
- **编译器**: BiSheng Enterprise 5.0.0.2 (clang 19.1.7), bisheng hmpi
- **登录节点**: login01, login02（无 RDMA，不能跑多节点 MPI）
- **计算节点**: cn 前缀（如 cn14047），有 RDMA/RoCE，通过 UCX/SDMA 通信
- **共享文件系统**: `/home/share/`、`/work_ssd/`（登录节点和计算节点都能访问）
- **计算节点 `/tmp`**: 本地盘，作业结束后不可访问，不要用来存输出

## 环境加载

每个 shell 会话都需要先加载环境：

```bash
source kp.sourceme
```

这会 `module purge` 然后加载 BiSheng 编译器、hmpi、cmake、netcdf 等。不 source 的话 `mpicc`、`cmake` 等命令都找不到。

`kp.sourceme` 内容参考：

```bash
export DIDA_PLATFORM=kp
module purge
module unuse /work_ssd/software/HPCKit/latest/modulefiles
module use /work_ssd/software/modulefile
module use /work_ssd/software/HPCKit/25.2.1/modulefiles
module load bisheng/compiler5.0.0.2/bishengmodule bisheng/hmpi25.2.1/release bisheng/kml25.2.1/kml
module load tool/cmake/3.28.2
module load lib/netcdf-clang/4.8.1-hpckit25.1.0.SPC001-bisheng4.2.0.2.B002-hmpi25.1.0.SPC001-hdf51.12.0-pnetcdf1.12.1
LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/work_ssd/software/HPCKit/25.2.1/compiler/gcc/lib64/
```

## 作业提交系统 (dsub)

### 核心命令

| 命令 | 用途 |
|------|------|
| `dsub ...` | 提交作业 |
| `djob` | 查看作业列表 |
| `djob -l <job_id>` | 查看作业详情（状态、节点、资源） |
| `dkill <job_id>` | 终止作业 |
| `dinfo -q` | 查看队列状态和可用节点数 |

### dsub 参数详解

```bash
dsub -q q_ky_perf1       # 队列名
  -nn 12                 # 节点数
  --replica 12           # 副本数（通常和 -nn 相同）
  -n my_job              # 作业名
  -x job                 # 节点独占
  --mpi hmpi             # MPI 类型（必须指定）
  -R "cpu=38"            # 每个副本的 CPU 核心数（必须指定）
  -T 600                 # 超时秒数（防挂死）
  -oo log.out            # stdout，覆盖模式
  -eo log.err            # stderr，覆盖模式
  -nl '!cn16062'         # 排除有问题的节点
  ./my_script.sh         # 要运行的脚本（必须有执行权限）
```

### 关键陷阱

1. **`--mpi hmpi` 和 `-R "cpu=N"` 必须在命令行指定。** 脚本内的 `#DSUB` 指令只有用 `dsub -s script.sh` 提交时才会被解析，用 `dsub ... ./script.sh` 提交时会被忽略。
2. **`-o`/`-e` 是追加写，`-oo`/`-eo` 是覆盖写。** 多次提交用 `-oo`/`-eo` 避免日志混在一起。
3. **脚本必须有执行权限**（`chmod +x`），否则 exit code 126。
4. **不指定 `--mpi hmpi`** 会导致 mpirun 找不到 MPI 库 → exit code 127。

### 监控作业

```bash
djob                                 # 列出所有作业
djob -l <job_id>                     # 查看详情
tail -f <work_dir>/log.out           # 跟踪 stdout
tail -f <work_dir>/log.err           # 跟踪 stderr（MPI/UCX 消息在这里）
dkill <job_id>                       # 终止卡死的作业
```

## 环境变量传播

**`export` 的环境变量只在第一个节点生效，其他节点的 MPI 进程看不到。** 所有跨节点需要的变量必须通过 `mpirun -x` 显式传递，包括 `OMP_NUM_THREADS`、`OMP_PROC_BIND`、`OMP_PLACES`、`PATH`、`LD_LIBRARY_PATH` 等。`-x VAR` 传当前值，`-x VAR=value` 设新值。写作业脚本时不要遗漏。

## CCS_ALLOC_FILE 与 mpirun

调度器将节点分配写入 `$CCS_ALLOC_FILE`，格式：`节点名 CPU数 副本ID`。**mpirun 不会自动读取此文件**，需要自行转换：

```bash
# 简单 hostfile
awk '{print $1 " slots=" $2}' ${CCS_ALLOC_FILE} > hostfile
mpirun --hostfile hostfile -n 4 ./app

# 精细 NUMA 绑核用 rankfile，参考 kp.sh 中的生成方式
```

## UCX/MPI 网络配置

Kunpeng 集群跨节点通信依赖 UCX。常用配置（通过 mpirun `-x` 传递，见上方完整示例）：

```bash
-x UCX_TLS=sm,rc                        # 共享内存 + 可靠连接
-x UCX_RC_VERBS_ROCE_LOCAL_SUBNET=y
-x UCX_RNDV_THRESH=512K
-x UCX_UD_VERBS_TX_QUEUE_LEN=1024
-x UCX_UD_VERBS_RX_QUEUE_LEN=32768
-x UCX_UD_VERBS_TIMEOUT=2400s
-x UCX_RC_TIMEOUT=2400s
-x UCX_RC_RETRY_COUNT=6
```

## 登录节点调试 MPI

登录节点没有 RDMA 网络，多进程 MPI 会报 `Failed to create UD QP`。强制使用共享内存传输：

```bash
mpirun -n 2 -x UCX_TLS=self,sm,shm -x UCX_NET_DEVICES= \
  --mca pml ucx --mca btl ^openib ./your_app
```

不太建议用登录节点跑应用。

## AI Agent 操作建议

- 每次操作前必须 `source kp.sourceme`。
- 在登录节点运行 mpirun 时用 `timeout` 包装或后台执行，防止卡死终端。
- 提交作业后用 `sleep N && djob` 轮询状态，不要阻塞等待。
- stdout (`-oo`) 和 stderr (`-eo`) 分开看：module/MPI 信息在 stderr，程序输出在 stdout。
- 输出文件路径一律用 `/home/share/...`，不要用 `/tmp`。
