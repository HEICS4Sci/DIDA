# 三阶段多级转发通信（3-Stage Grouping）

本文档基于 `trans_mstage.cpp` 中的 `calc_3stage_grouping_chains` 函数，结合 306,000 sender × 10,240 receiver 的超大规模实际运行日志进行分析。

## 通信路径

三阶段通信的数据流为：

```
Sender → fwd1 → fwd2 → Receiver    (chain_len = 4)
```

## 分组策略

### 核心思想

使用**立方根（cbrt）分解**，将 sender 和 receiver 各自分成两级分组（super-group / sub-group）。每一跳的扇入/扇出都约为 ∛N，从而将原本 O(N) 的点对点连接数降到 O(∛N)。

### Sender 分组

以实际运行 S=306,000 为例：

- ⌈∛306000⌉ = 68，所以 Gs1 = Gs2 = 68
- sgrp_size = ⌈306000 / (68×68)⌉ = 67

分组层次：

```
全部 sender (306,000)
 ├─ super-group 0  (4,556 个 sender)
 │   ├─ sub-group 0  (67 个 sender)
 │   ├─ sub-group 1  (67 个 sender)
 │   └─ ...共 Gs2=68 个 sub-group
 ├─ super-group 1
 │   └─ ...
 └─ ...共 Gs1=68 个 super-group
```

- **super-group**：共 Gs1=68 个，每个包含 Gs2 × sgrp_size = 68×67 = 4,556 个 sender
- **sub-group**：共 Gs1×Gs2 = 4,624 个，每个包含 sgrp_size = 67 个 sender

### Receiver 分组

以实际运行 R=10,240 为例：

- ⌈∛10240⌉ = 22，所以 Gr1 = Gr2 = 22
- rgrp_size = ⌈10240 / (22×22)⌉ = 22

分组层次：

```
全部 receiver (10,240)
 ├─ super-group 0  (484 个 receiver)
 │   ├─ sub-group 0  (22 个 receiver)
 │   ├─ sub-group 1  (22 个 receiver)
 │   └─ ...共 Gr2=22 个 sub-group
 ├─ super-group 1
 │   └─ ...
 └─ ...共 Gr1=22 个 super-group
```

- **super-group**：共 Gr1=22 个，每个包含 Gr2 × rgrp_size = 22×22 = 484 个 receiver
- **sub-group**：共 Gr1×Gr2 = 484 个，每个包含 rgrp_size = 22 个 receiver

## 转发节点索引

### fwd1（第一级转发）

- 索引维度 = **(sender 子组, receiver 超级组)**
- `fwd1_slot = my_gssl * Gr1 + rsg`
- 槽位总数 = (Gs1 × Gs2) × Gr1 = 4,624 × 22 = **101,728**
- 含义：每个 sender sub-group 对每个 receiver super-group 都有一个 fwd1 节点

### fwd2（第二级转发）

- 索引维度 = **(sender 超级组, receiver 子组)**
- `fwd2_slot = my_ssg * total_receiver_subgroups + grsl`
- 槽位总数 = Gs1 × (Gr1 × Gr2) = 68 × 484 = **32,912**
- 含义：每个 sender super-group 对每个 receiver sub-group 都有一个 fwd2 节点

### 转发进程选取（compute_fwd_ranks）

`compute_fwd_ranks` 从 `pool_color` 对应的候选进程池中（本例为 306,000 个进程），通过等间距映射为每个槽位分配一个实际的 MPI rank：

```cpp
result[k] = fwd_pool[(int)((long long)k * pool_size / num_fwds)];
```

当 pool_size > num_fwds 时，等间距抽样；当 pool_size < num_fwds 时，部分进程承担多个槽位。

## 三阶段路由

每一跳在分组层次上逐级聚合与分发：

```
Stage 0:  Sender → fwd1
          fwd1 由 (sender sub-group, receiver super-group) 唯一确定
          ■ 聚合: 同一 sender sub-group 的 67 个 sender 汇聚到同一个 fwd1
          ■ 分发: 发往 Gr1=22 个不同的 receiver super-group 方向

Stage 1:  fwd1 → fwd2
          fwd2 由 (sender super-group, receiver sub-group) 唯一确定
          ■ 聚合: 同一 sender super-group 内的 Gs2=68 个 fwd1 汇聚到同一个 fwd2
          ■ 分发: 发往 Gr2=22 个不同的 receiver sub-group 方向

Stage 2:  fwd2 → Receiver
          ■ 分发: 发给目标 receiver sub-group 内的 22 个成员
```

### 示意图

```
306,000 Senders                                              10,240 Receivers
┌──────────────────────────────┐                             ┌───────────────────┐
│ 68 super-groups              │                             │ 22 super-groups   │
│  └─ 每个含 68 sub-groups     │                             │  └─ 每个含 22     │
│      └─ 每个含 67 members    │                             │      sub-groups   │
└──────────────┬───────────────┘                             │      └─ 每个含    │
               │                                             │         22 members│
               │ stage 0                                     └─────────┬─────────┘
               │ 同 sub-group 的 67 个 sender                          │
               │ 汇聚到同一 fwd1                                       │
               ▼                                                       │
         ┌───────────┐                                                 │
         │   fwd1    │  101,728 个                                     │
         │           │  索引=(sender sub-grp, recv super-grp)          │
         └─────┬─────┘                                                 │
               │ stage 1                                               │
               │ 同 super-group 的 68 个 fwd1                          │
               │ 汇聚到同一 fwd2                                       │
               ▼                                                       │
         ┌───────────┐                                                 │
         │   fwd2    │  32,912 个                                      │
         │           │  索引=(sender super-grp, recv sub-grp)          │
         └─────┬─────┘                                                 │
               │ stage 2                                               │
               │ 发给目标 sub-group 的 22 个 receiver                   │
               └───────────────────────────────────────────────────────┘
```

## 每一跳的扇入/扇出

| 阶段 | 发送方 | 接收方 | 扇出（send_peers） | 扇入（recv_peers） |
|------|--------|--------|-------------------|-------------------|
| Stage 0 | sender | fwd1 | Gr1 = 22 | sgrp_size = 67 |
| Stage 1 | fwd1 | fwd2 | Gr2 = 22 | Gs2 = 68 |
| Stage 2 | fwd2 | receiver | rgrp_size = 22 | — |

实际日志验证（rank 0）：

```
stage 0: send_peers=22  recv_peers=67
stage 1: send_peers=22  recv_peers=68
stage 2: send_peers=22  recv_peers=0    (rank 0 不是 receiver，所以 recv=0)
```

每一跳最大连接数被控制在 **~68** 量级（∛306000）或 **~22** 量级（∛10240），相比直连模式下每个 sender 需要连接多达 10,240 个 receiver，通信对端数降低了两到三个数量级。

## Locality 模式（`3stage_locality`）

默认的 `3stage` 模式使用全局等间距选取 fwd 进程，fwd 可能分布在任意位置。`3stage_locality` 模式改为从 sender 的 sub-group / super-group 内部选取 fwd，使通信尽可能局部化。

### 选取策略：stride-3 交错

在每个 sub-group（67 个成员）内部，用 stride=3 + 不同 offset 做三路交错，保证 fwd1、fwd2、纯 sender 完全不重叠：

```
sub-group 内 67 个成员:

位置:   0  1  2 | 3  4  5 | 6  7  8 | ...  | 63 64 65 | 66
stride:  ×3      ×3        ×3               ×3
角色:   f1 f2 S   f1 f2 S   f1 f2 S   ...    f1 f2  S    S

f1 = fwd1 候选 (offset=0, positions 0,3,6,...,63 → 22 个)
f2 = fwd2 候选 (offset=1, positions 1,4,7,...,64 → 按需取 7~8 个)
S  = 纯 sender (offset=2, positions 2,5,8,...   → 剩余 ~37 个)
```

- **fwd1**：每个 sub-group 取 Gr1=22 个，`pos = r * 3`（offset=0）
- **fwd2**：每个 super-group 需要 484 个，轮询 Gs2=68 个 sub-group，每个取 7~8 个，`pos = k * 3 + 1`（offset=1）

### 通信局部性层次

| 阶段 | 通信范围 | 进程规模 |
|------|---------|---------|
| Stage 0: sender → fwd1 | sub-group 内 | ~67 个进程 |
| Stage 1: fwd1 → fwd2 | super-group 内 | ~4,556 个进程 |
| Stage 2: fwd2 → receiver | 跨组到 receiver 侧 | 全局 |

### 使用方式

将 style 字符串中的 `3stage` 替换为 `3stage_locality` 即可，其余选项（`fastsetup`、`persistentbuffer`、`color:` 等）保持不变：

```
3stage_locality+fastsetup+persistentbuffer+color:10000
```

## 对应代码

- 默认模式：`calc_3stage_grouping_chains` + `compute_fwd_ranks`（全局等间距）
- Locality 模式：`calc_3stage_grouping_chains_locality` + `compute_fwd_ranks_locality`（组内 stride 交错）

路由逻辑（分组、槽位索引、chain 构建）两者完全相同，仅 fwd rank 的选取方式不同。关键代码片段：

```cpp
// cbrt 分解（两种模式共用）
int Gs1 = std::max(1, (int)ceil(cbrt((double)S)));
int Gs2 = std::max(1, (int)ceil(cbrt((double)S)));
int Gr1 = std::max(1, (int)ceil(cbrt((double)R)));
int Gr2 = std::max(1, (int)ceil(cbrt((double)R)));

// 路由（两种模式共用）
int fwd1_slot = my_gssl * Gr1 + rsg;
int fwd2_slot = my_ssg * total_receiver_subgroups + grsl;
c.chain[0] = sender;
c.chain[1] = fwd1_ranks[fwd1_slot];
c.chain[2] = fwd2_ranks[fwd2_slot];
c.chain[3] = receiver;

// locality 模式的 fwd 选取
// fwd1: stride=3, offset=0, within sub-group
int pos = r * 3;
fwd1_ranks[g * Gr1 + r] = senders[base + pos % actual_size];
// fwd2: stride=3, offset=1, round-robin across sub-groups within super-group
int pos = k * 3 + 1;
fwd2_ranks[ssg * total_recv_subgroups + r] = senders[base + pos % actual_size];
```
