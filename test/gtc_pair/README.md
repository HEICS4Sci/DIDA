# 灵晟 GTC 三路径对照

本目录用于 100 km、16 成员、两个周期的 KP 算例。三条路径共用一个带计时的 DIDA 二进制和每个 NUMA 的副本，DA 与 NN 分别使用一个节点的 16 个 rank。每个 rank 使用 36 个线程。

| 目录 | 通信实现 | 计划和同步 |
|---|---|---|
| `mpi` | DIDA 原生 MPI GTC | 按阶段投递非阻塞请求并等待本进程完成 |
| `bridge` | `DIDA_FE_EXCHANGE=gtc3` | DIDA 的 `gtc_plan_build` 生成动作，FE 执行 put/get，`DIDA_FE_GTC3_SYNC=event` |
| `sdk` | `DIDA_FE_EXCHANGE=alltoallv` | FE 原生 GTC3，从计数推导路径。专用构建按 DIDA 正向链反向转发，每阶段每对端整包传输 |

## 构建和运行

- 在独立 DIDA 工作树中保留 KP 的 `check.sh`、`compile.sh`、`kp.sourceme`、依赖库及 `test/scripts`。当前脚本的目录约定为 `~/DIDA-master/build-fe-gtc-clock01` 和 `~/FE-gtc-clock01`。FE 示例启动目录为 `launch`，使用本次 FE 源码及配套的 CoupledTask 启动示例。其他输入包括离线 hiredis 源码、绑核探针和已确认的 64 个参考输出，具体位置见脚本。
- 编译和试验在分配的计算节点内执行。提交前在同一 shell 加载 `source ~/DIDA-master/kp.sourceme`。先以 `bash build.sh` 构建专用 SDK 和 DIDA，核对生成的副本、`fs_gtc_trace_emit` 和构建成功标记。普通 FE SDK 构建省略对照代码。
- 使用一次独占的双节点分配，两个节点须满足 HMPI 的拓扑要求。每节点申请 580 CPU、200 GiB，两个副本执行一个批处理入口 `bash run.sh`。脚本从实际分配提取节点，按名称排序，DA 在首节点、NN 在另一台。每个 rank 启动前核对实际主机、CPU 集和 NUMA，运行中另有逐线程采样。
- 固定三轮顺序为 `bridge mpi sdk`、`mpi sdk bridge`、`sdk bridge mpi`。每轮检查输出文件和放置记录，最后跨三轮复查。每个子目录保留退出码、时间边界、rank 日志、探针及计时摘要。FE 还需要检查清理状态。失败、落点变更或输出不一致的样本不进入配对结果。

## 计时

在每次启动前和退出后，`clocks.py` 通过已获配节点间的 SSH 通道测量单调时钟偏移。使用最短往返时延样本估计偏移，并保存该时延。校准过程在应用计时区间之外。日志按事件顺序输出，SDK 逐对端记录暂存在调用端缓冲区，完成计时后再写出。

| 日志 | 记录内容 |
|---|---|
| `[gtc-setup]` | 桥接客户端打开与布局握手的起止时间 |
| `[gtc-time]` | 本次调用的准备、执行、最终确认秒数。执行包含最终确认 |
| `[gtc-clock]` | 数据阶段开始、进入最终确认、返回的单调时钟。MPI 的后两个时间相同 |
| `[gtc-stage]`、`[gtc-link]` | 阶段计时和逐对端发送字节数 |
| `[gtc-mpi]` | 阶段、开始投递的时间、投递耗时、等待耗时 |
| `[gtc-op]` | 键、写标记、远端标记、开始、定位完成、请求发出、响应收到、读取正文开始、结束。仅远端 get 具有中间三个网络时间戳 |
| `[gtc-overflow]` | 记录数超出容量，本次数据无效 |

离线使用工作区 `fe_prof/check_gtc_clocks.py` 复核。逐对端核对两方向、各阶段、字节数以及 FE 写读配对，并将同一事件的 32 份时间线投影到批处理主机时钟。接收方可能提前进入，发送方的结束确认也可能包含对端仍在取数的时间。分析时分别记录最晚进入、最晚进入数据阶段、最后一次本地数据工作完成和最晚返回。
