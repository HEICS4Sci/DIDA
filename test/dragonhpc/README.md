# 灵晟双节点 DragonHPC 数值验证

这套脚本使用 DragonHPC 0.15.0、站点 HMPI 和 Donau。用同一份 100 km 风乌 C2 四周期案例检查框架启动和跨节点数据交换。没有计时对比。

| 模式 | Dragon 管理的任务 | DA 与 NN 之间的传输 |
|---|---|---|
| `gtc` | 批处理节点上的一个 32 rank HMPI 作业 | 保留 DIDA 原生 GTC |
| `ddict` | 每节点一个独立的 16 rank HMPI 作业 | 两个 DDict 管理器。写入后由唯一接收者按键取走 |
| `queue` | 同上 | 每个接收 rank 一个 Queue。按消息键缓存乱序到达的块 |

运行时按主机名排序，第一台为 DA，第二台为 NN。每个进程绑定到本节点对应的 NUMA 域，使用从 `38 * local_rank` 开始的 20 个核。全程使用原生风乌推理和 FP32 耦合场。两组独立任务先由各自的 rank 0 互换布局表，再在组内广播。每个时间步的键包含方向、事件、源和目的 rank。每次跨组传输覆盖 16 × 16 对进程。程序共享 FE 已有的打包和解包逻辑，无需链接 FE SDK。

## 运行环境

在本地提交后导出 Linux 版本，上传到灵晟用户目录下独立的 `<工作区>/DIDA`。提交脚本在上级工作区创建作业目录和日志。保留以下已部署的路径。

- `~/DIDA-master/kp.sourceme` 提供站点编译、MPI 和数学库环境
- `~/dragonhpc/0.15.0-py311/env.sh` 提供 Python 3.11、Dragon 运行时和头文件
- `~/DIDA-master/gtc-ls2-1228a/run-2786413/mpi` 保存原生 GTC 的输入、诊断场和 rank 日志

输入来自 `test/namelists/L1/L1-100km-cfengwu-C2-smoke-4c.input`。独立任务使用 `dragon-4c.input`，仅替换 `comm_middleware`。Dragon 运行时通过作业内的配置文件将网络发现和后端分发交给 HMPI。Dragon 与外部进程之间的连接信息只在作业期间使用。临时描述符文件只存连接信息，布局表和数值数据均由 Dragon 传输。

## 编译和提交

以下命令从工作区执行。使用两份独立的源码导出可同时保留原生和启用 Dragon 传输的可执行文件。先在原生工作区设置 `mode=native`，再在另一份工作区设置 `mode=coupled` 后重复构建。申请 24 核，单次编译上限 900 秒。

```bash
mode=native
source ~/DIDA-master/kp.sourceme
dsub -q q_hpcapp -nn 1 --mpi hmpi --replica 1 -n "drbuild-$mode" \
    -R 'cpu=24;mem=32G' -T 900 -oo "$PWD/build-$mode.out" -eo "$PWD/build-$mode.err" \
    bash "$PWD/DIDA/test/dragonhpc/build.sh" "$mode"
```

确认构建作业成功。每次只提交一个验证作业，上一项通过后再继续。每个小型探针申请两台各 4 核的节点，四周期案例每台申请 328 核，上限 600 秒。提交脚本已加载站点环境。

```bash
# 原生工作区
bash DIDA/test/dragonhpc/submit.sh probe
bash DIDA/test/dragonhpc/submit.sh gtc

# 启用 Dragon 传输的工作区
bash DIDA/test/dragonhpc/submit.sh ddict-ping
bash DIDA/test/dragonhpc/submit.sh ddict
bash DIDA/test/dragonhpc/submit.sh queue-ping
bash DIDA/test/dragonhpc/submit.sh queue
```

## 验收

用 `djob -l <作业号>` 检查终态为 `SUCCEEDED`，调度器的两个退出码和运行目录里的 `exit-code` 均为 0。检查 `dragon.log` 中的任务退出码和 `DIDA_DRAGON_OK`。探针分别检查 HMPI 在两台机器各启动一个进程，以及原生客户端双向收发 256 字节与 552 KiB 消息。

四周期正式作业生成以下三份可复核的结果。

- `numeric.json` 记录诊断场覆盖、有限性、逐文件比对和逐 rank 的 CHK。核对 128 个文件与 128 条 CHK 均与原生 GTC 一致。CHK 是日志里的聚合值，不能替代所有原始集合成员的逐字节检查。
- `hashes.json` 记录 128 个二进制文件的 SHA-256。文件覆盖四个时次的五种变量、13 层、256 × 128 网格上的背景均值、分析增量和同化前后离散度。
- `audit.json` 记录 32 个 rank 的主机、核掩码、NUMA 域和进程组大小。DDict 和 Queue 模式还检查双方均正常完成、每个 rank 收发 64 个数据块、两侧 rank 0 各额外收发一张布局表，以及退出时没有待匹配的消息。

## 灵晟验证记录

2026-12-30 的三组四周期作业均在 `cn22916` 运行 DA，在 `cn22917` 运行 NN，调度和脚本退出码均为 0。每组 128 份诊断场的 SHA-256 以及 128 条逐 rank 的 CHK 与原生 GTC 作业 `2786413` 一致。

| 方案 | 作业号 | 验证范围 |
|---|---|---|
| Dragon+GTC | 2811746 | 原生构建 `fd058f6`，启动脚本 `4ded398` |
| Dragon+DDict | 2811972 | `8d5c49c`，两个管理器 |
| Dragon+Queue | 2812056 | `8d5c49c`，32 个接收队列 |

两种 Dragon 传输各完成 2,050 次写入和 2,050 次取出，含两张布局表。各自的收发字节总数均为 1,157,628,416，32 个客户端退出时的待匹配消息均为 0。三组分次申请资源，这些结果仅用于数值和功能验证。
