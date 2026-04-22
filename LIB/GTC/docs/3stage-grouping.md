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

## Rack 模式（`3stage_rack`）

### 设计动机

`3stage_locality` 模式的 fwd1 从 sender sub-group 内部选取，但 sub-group 的成员由全局 rank 序号连续划分，并不一定在同一物理机架。`3stage_rack` 模式改为按**物理机架拓扑**做第一级聚合：同一 rack 内的 sender 先汇聚到 rack 本地的 fwd1，利用 rack 内的高带宽网络（同交换机下直连），减少跨 rack 通信量。

### 数据流

```
sender → fwd1 (rack 内) → fwd2 (全局) → receiver    (chain_len = 4)
```

- **Stage 0**: rack 内聚合，sender 发送到同 rack 的 fwd1（带宽高、延迟低）
- **Stage 1+2**: 标准的 sqrt 两级分发（fwd1 → fwd2 → receiver），与 cbrt 模式类似但使用 sqrt 分解

### 分组策略

不同于 cbrt 模式对 sender 做两级 cbrt 分解，rack 模式的 sender 分组由**物理拓扑**决定：

1. **Rack 子组（rack sub-group）**: 同一 rack 内的 sender 按 `rackgrp_size` (rg) 切分
   - 每 rack 的子组数 = ⌈senders_per_rack / rg⌉
   - 总子组数 Nrg = num_racks × subgroups_per_rack

2. **Fwd1 super-group**: 对 Nrg 个 rack 子组做 sqrt 分解
   - Gf = ⌈√Nrg⌉，fgrp_size = ⌈Nrg / Gf⌉

3. **Receiver 分组**: 同样用 sqrt 分解
   - Gr = ⌈√R⌉，rgrp_size = ⌈R / Gr⌉

### 转发节点

| 层级 | 索引维度 | 槽位数 | 选取方式 |
|------|---------|--------|---------|
| fwd1 | (rack 子组) | Nrg | rack 内 cursor++ 轮询 |
| fwd2 | (fwd1 super-group, receiver group) | Gf × Gr | 全局等间距 |

### 三阶段路由

```
Stage 0:  Sender → fwd1
          fwd1 由 sender 所属的 rack 子组唯一确定
          ■ 聚合: 同一 rack 子组的 rg 个 sender 汇聚到 1 个 fwd1
          ■ 关键: 全部在同一物理 rack 内，利用 rack 内高带宽

Stage 1:  fwd1 → fwd2
          fwd2 由 (fwd1 super-group, receiver group) 确定
          ■ 聚合: 同一 fwd1 super-group 的 fgrp_size 个 fwd1 汇聚到同一 fwd2
          ■ 分发: 发往 Gr 个不同的 receiver group

Stage 2:  fwd2 → Receiver
          ■ 分发: 发给目标 receiver group 内的 rgrp_size 个成员
```

### 与 cbrt 模式的关键差异

| 特性 | 3stage (cbrt) | 3stage_rack |
|------|--------------|-------------|
| sender 分组 | 全局 cbrt 分解 | 物理 rack + rg 切分 |
| fwd1 选取 | 全局等间距 / sub-group 内 | rack 内轮询 |
| fwd1 数据量 | sgrp × (Gr2×rgrp/R) × D_s | **rg × D_s (全部 receiver)** |
| 第一跳物理特性 | 可能跨 rack | 保证 rack 内 |
| sender 出向连接数 | Gr1 个 fwd1 peer | **1 个 fwd1 peer** |

**核心差异**: cbrt 的 fwd1 索引为 (sender sub-group, receiver **super-group**)，只负责 1/Gr1 的 receiver 方向。而 rack 的 fwd1 索引仅按 sender 分组，负责**全部 receiver 方向**。这导致 rack 模式 fwd1 的数据量远大于 cbrt。

### Buffer 规模分析

#### Overlap 模型

在 DA-NN 通信场景中（网格 3600×1801×70, DA 850×360=306,000 进程, NN 10,240 进程）：

- 每个 NN rank 覆盖全空间网格（按 ensemble member 分），每个 DA rank 只覆盖一小块 patch
- 任意 (sender, receiver) 对的 overlap = V / max(S, R) ≈ 1,483 elements
- 每个 DA sender 总发送量 D_s = overlap × R = V × R / max(S,R) ≈ **116 MB**
- 每个 NN sender 总发送量 D_s = V ≈ **3,463 MB**（全网格）

#### Buffer 公式

```
fwd1_total = 3 × rg × D_sender       （recv + send + fwd_buf，3 份相同数据量）
fwd2_total = 3 × T_total / fwd2_slots （T_total = V × min(S,R)）
worst_rank = D_sender + fwd1_total + fwd2_total  （同时担任 sender + fwd1 + fwd2）
```

#### DA→NN 方向 (S=306,000, R=10,240)

DA 侧约 150 racks，~2,040 senders/rack。节点约束: 128 GB DDR, 16 DA/node → 可用 ~6.3 GB/rank。

| rg | Nrg | Gf | Gr | fwd1/slot | fwd2/slot | worst DA rank | 可行? |
|----|------|----|----|-----------|-----------|---------------|------|
| 4 | 76,500 | 277 | 102 | 1,390 MB | 3,799 MB | 5,305 MB (5.2 GB) | ✓ |
| 8 | 38,250 | 196 | 102 | 2,781 MB | 5,376 MB | 8,273 MB (8.1 GB) | ✗ |
| 16 | 19,200 | 139 | 102 | 5,562 MB | 7,625 MB | 13,303 MB (13.0 GB) | ✗ |
| 32 | 9,600 | 98 | 102 | 11,124 MB | 10,752 MB | 22.0 GB | ✗ |
| 64 | 4,800 | 70 | 102 | 22,248 MB | 15,141 MB | 36.6 GB | ✗ |

对比 cbrt 基线: worst DA rank ≈ 4,619 MB (4.5 GB, 日志实测 5,273 MB)

**结论**: DA→NN 方向仅 rg=4 满足内存限制，rg≥8 时 fwd1+fwd2 总量超出单 rank 可用内存。

#### NN→DA 方向 (S=10,240, R=306,000)

每个 NN sender 发送全网格 V=3,463 MB，fwd1 buffer = 3 × rg × 3,463 MB：

| rg | fwd1/slot |
|----|-----------|
| 4 | **41,551 MB** (40.6 GB) |
| 8 | 83,103 MB (81.2 GB) |

**结论**: NN→DA 方向完全不可行。即使 rg=1（退化为 2-stage），fwd1 仍需 10.4 GB。原因是 D_sender=V 过大，rack 聚合会将多个 full-grid sender 的数据堆到单一 fwd1 上。

#### 瓶颈本质

```
                        cbrt fwd1                    rack fwd1
                        ─────────                    ─────────
sender 维度聚合:    sgrp_size=67 senders         rg senders
receiver 维度拆分:  1/Gr1 = 1/22 方向             全部 receiver 方向
数据量:            67 × (1/22) × D_s              rg × D_s
                   = 3.05 × D_s                   = rg × D_s
```

rack 的 fwd1 比 cbrt 的 fwd1 数据量大 `rg × Gr1 / sgrp_size` 倍。在目标规模下:
- rg=4: 4 × 22 / 67 = **1.31×**（接近 cbrt）
- rg=8: 8 × 22 / 67 = **2.63×**（已超限）
- rg=32: 32 × 22 / 67 = **10.5×**

### 已知问题与改进方向

1. **fwd1 节点分布不均**: `compute_fwd1_ranks_rack` 使用 `cursor++` 顺序选取，导致 fwd1 集中在 rack 内前几个节点。建议改为等间距选取:

   ```cpp
   // 当前: cursor++, fwd1 集中在前几个节点
   fwd1_ranks[g] = pool[cursor % pool_size]; cursor++;

   // 改进: 等间距, fwd1 分散到 rack 内所有节点
   fwd1_ranks[g] = pool[(int)((long long)g_in_rack * pool_size / num_fwd1_in_rack)];
   ```

2. **同时担任 fwd1+fwd2 的 rank**: 约 0.8%~2.3% 的 DA rank 同时承担两种角色，buffer 为 worst-case。可通过将 fwd1 rank 排除出 fwd2 候选池来避免。

3. **fwd1 不拆分 receiver 维度（根本瓶颈）**: 见下方 "Rack-Cbrt 混合方案" 的分析。

### 使用方式

```
3stage_rack+rackgrp:4+fastsetup+persistentbuffer+color:10000
```

- `3stage_rack`: 启用 rack 模式
- `rackgrp:N`: 设置 rackgrp_size（默认 512，在当前实现下建议使用 4）

### 适用场景建议

| 方向 | 方案 | worst DA rank | Stage 0 rack 内 | 说明 |
|------|------|--------------|----------------|------|
| DA→NN | `rack_cbrt` rg=32~96 (待实现) | **2.9~5.6 GB** | ✓ | 最优: buffer 低 + rack 内 |
| DA→NN | `3stage_rack` rg=4 (当前) | ~5.2 GB | ✓ | rg 受限，聚合效果有限 |
| DA→NN | `3stage` cbrt (现有) | ~4.5 GB | ✗ | 基线 |
| NN→DA | `3stage` cbrt (现有) | ~4.5 GB | ✗ | rack 模式不适合此方向 |

## Rack-Cbrt 混合方案（`rack_cbrt`，待实现）

### 动机

当前 `3stage_rack` 的瓶颈在于 fwd1 不拆分 receiver 维度——每个 fwd1 聚合 rg 个 sender 去往**全部** R 个 receiver 方向的数据，导致 fwd1 buffer 随 rg 线性增长且乘以 R：

```
rack fwd1 数据量 = rg × R × overlap = rg × D_sender
```

而 cbrt 的 fwd1 索引为 (sender sub-group, receiver **super-group**)，只负责 1/Gr1 的 receiver 方向：

```
cbrt fwd1 数据量 = sgrp × (R/Gr1) × overlap = sgrp × (1/Gr1) × D_sender
```

自然的改进思路是：**保留 rack 分组（确保 Stage 0 rack 内），同时在 fwd1 加上 receiver 超级组索引**。

### 核心变化

```
当前 3stage_rack:    fwd1[rack_subgrp]                   → 负责 ALL receiver
改进 rack_cbrt:      fwd1[rack_subgrp, recv_supergroup]   → 只负责 1/Gr1 receiver
```

fwd1 数据量从 `rg × R × ovlp` 降为 `rg × (R/Gr1) × ovlp`，下降 **Gr1 倍**（目标规模下 Gr1=22）。

### 分组策略

1. **Sender 分组**: 与 `3stage_rack` 相同，按物理 rack 切分
   - rack 子组大小 = rg，总子组数 Nrg = num_racks × ⌈senders_per_rack / rg⌉
   - rack 子组再做 sqrt 分解为超级组: Gs1_rack = ⌈√Nrg⌉

2. **Receiver 分组**: 与 cbrt 相同，用 cbrt 分解
   - Gr1 = Gr2 = ⌈∛R⌉ = 22
   - rgrp = ⌈R / (Gr1×Gr2)⌉ = 22

3. **fwd1 索引**: (rack 子组, receiver 超级组)
   - 槽位数 = Nrg × Gr1
   - 每个 fwd1 从对应 rack 内选取（rack 内高带宽）

4. **fwd2 索引**: (sender 超级组, receiver 子组) —— 与 cbrt 结构完全相同
   - 槽位数 = Gs1_rack × (Gr1 × Gr2)

### 三阶段路由

```
Stage 0:  Sender → fwd1[rack_subgrp, recv_supergrp]
          ■ 聚合: 同一 rack 子组的 rg 个 sender 汇聚到同一 fwd1
          ■ 拆分: 按 Gr1 个 receiver 超级组方向分发
          ■ sender 连 Gr1 个 fwd1 peer, 全部 rack 内

Stage 1:  fwd1 → fwd2[sender_supergrp, recv_subgrp]
          ■ 聚合: 同一 sender 超级组的 Gs2_rack 个 fwd1 汇聚到同一 fwd2
          ■ 拆分: 按 Gr2 个 receiver 子组方向分发

Stage 2:  fwd2 → Receiver
          ■ 分发: 发给目标 receiver 子组内的 rgrp 个成员
```

### Buffer 分析 (DA→NN, S=306,000, R=10,240)

```
fwd1_data  = rg × (Gr2 × rgrp) × overlap    (只处理 1/Gr1 receiver 方向)
fwd2_data  = Gs2_rack × rg × rgrp × overlap  (与 cbrt 结构相同)
worst_rank = D_sender + 3×fwd1_data + 3×fwd2_data
```

因为 `fwd1_data / cbrt_fwd1_data = rg / sgrp`，当 rg < sgrp=67 时，rack_cbrt 的 fwd1 比 cbrt 还小。

| 方案 | rg | fwd1 buffer | fwd2 buffer | worst DA rank | Stage 0 rack 内 | sender peers |
|------|-----|------------|------------|---------------|----------------|-------------|
| **cbrt (基线)** | 67 | 1,101 MB | 3,403 MB | **4,619 MB (4.5 GB)** | 否 | 22 (跨 rack) |
| rack (当前) | 4 | 1,390 MB | 3,799 MB | 5,305 MB (5.2 GB) | 是 | 1 |
| rack (当前) | 8 | 2,781 MB | 5,376 MB | 8,273 MB (8.1 GB) ✗ | 是 | 1 |
| **rack_cbrt** | **16** | **263 MB** | **1,661 MB** | **2,040 MB (2.0 GB) ✓** | **是** | **22 (rack 内)** |
| **rack_cbrt** | **32** | **526 MB** | **2,342 MB** | **2,984 MB (2.9 GB) ✓** | **是** | **22 (rack 内)** |
| **rack_cbrt** | **64** | **1,052 MB** | **3,298 MB** | **4,465 MB (4.4 GB) ✓** | **是** | **22 (rack 内)** |
| **rack_cbrt** | **96** | **1,577 MB** | **4,087 MB** | **5,780 MB (5.6 GB) ✓** | **是** | **22 (rack 内)** |
| rack_cbrt | 128 | 2,103 MB | 4,684 MB | 6,903 MB (6.7 GB) ✗ | 是 | 22 (rack 内) |

### 关键优势

1. **buffer 更低**: rack_cbrt(rg=32) worst=2.9 GB，比 cbrt 的 4.5 GB 低 36%，比当前 rack(rg=4) 的 5.2 GB 低 44%

2. **rg 可取更大值**: rg 上限从当前 rack 的 4 提升到 **96**（~24×），rack 内聚合效果大幅增强

3. **Stage 0 保证 rack 内**: sender 的 22 个 fwd1 peer 全部在同 rack 内（高带宽、低延迟）

4. **为什么比 cbrt 还小？**
   - fwd1: `rg/sgrp` = 32/67 = 0.48，fwd1 只有 cbrt 的一半
   - fwd2: `senders_per_super = Gs2_rack × rg` = 98×32 = 3,136，小于 cbrt 的 68×67 = 4,556

### 代价

- sender 出向 peer 从 1 个（当前 rack）增加到 Gr1=22 个，但全部 rack 内
- fwd1 槽位数更多（Nrg × Gr1 vs Nrg），每个 rack 需要提供更多 fwd1 rank

### 实现要点

在现有 `calc_3stage_rack_chains` 基础上改动：

```cpp
// receiver 维度沿用 cbrt 分解
int Gr1 = std::max(1, (int)ceil(cbrt((double)R)));
int Gr2 = Gr1;
int rgrp = (R + Gr1 * Gr2 - 1) / (Gr1 * Gr2);

// sender 维度: rack 子组做 sqrt 分解为超级组
int Gs1_rack = std::max(1, (int)ceil(sqrt((double)Nrg)));
int Gs2_rack = (Nrg + Gs1_rack - 1) / Gs1_rack;

// fwd1: (rack 子组, recv 超级组), 从 rack 内选取
// 每个 rack 子组需要 Gr1 个 fwd1 (各对应一个 recv super-group)
fwd1_slots = Nrg * Gr1;
fwd1_ranks[rgrp_idx * Gr1 + rsg] = rack_pool[...];  // rack 内等间距

// fwd2: (sender 超级组, recv 子组), 全局选取
fwd2_slots = Gs1_rack * Gr1 * Gr2;
fwd2_ranks[ssg * (Gr1 * Gr2) + grsl] = fwd_pool[...];  // 全局等间距

// 路由
int rsg  = ri / (Gr2 * rgrp);          // receiver super-group
int grsl = ri / rgrp;                   // receiver sub-group (global)
int ssg  = rgrp_idx / Gs2_rack;        // sender super-group
c.chain[0] = senders[si];
c.chain[1] = fwd1_ranks[rgrp_idx * Gr1 + rsg];
c.chain[2] = fwd2_ranks[ssg * (Gr1 * Gr2) + grsl];
c.chain[3] = recvers[ri];
```

### NN→DA 方向

对于 NN→DA (S=10,240, R=306,000)，rack_cbrt 同样可用（Gr1=68）：

- rg=4: fwd1=619 MB, fwd2=464 MB, worst_DA=1.2 GB ✓（相比当前 rack 的 40+ GB）
- 但 Stage 0 不保证 rack 内（NN sender 和 DA fwd1 不在同一 rack），纯粹作为 buffer 优化

建议: DA→NN 使用 `rack_cbrt`（Stage 0 rack 内 + buffer 小），NN→DA 继续使用 `3stage` cbrt 或也改用 `rack_cbrt`（buffer 更优但无 rack 内优势）。

## 对应代码

- 默认模式：`calc_3stage_grouping_chains` + `compute_fwd_ranks`（全局等间距）
- Locality 模式：`calc_3stage_grouping_chains_locality` + `compute_fwd_ranks_locality`（组内 stride 交错）
- Rack 模式：`calc_3stage_rack_chains` + `compute_fwd1_ranks_rack`（rack 内轮询）+ `compute_fwd_ranks`（fwd2 全局等间距）
- Rack-Cbrt 混合模式（待实现）：在 Rack 模式基础上为 fwd1 增加 receiver 超级组维度

关键代码片段：

```cpp
// === cbrt / locality 模式 ===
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

```cpp
// === rack 模式 ===
// rack 分组 (build_rack_grouping): 按物理 rack 切分 sender
rack_grouping_info rgi = build_rack_grouping(senders, all_rack_ids, rackgrp_size);

// stage 1+2 的 sqrt 分解
int Gf = std::max(1, (int)ceil(sqrt((double)Nrg)));
int Gr = std::max(1, (int)ceil(sqrt((double)R)));

// fwd1 选取: rack 内 cursor++ 轮询
fwd1_ranks[g] = rack_pool[cursor % rack_pool_size]; cursor++;

// fwd2 选取: 全局等间距 (与 cbrt 模式的 compute_fwd_ranks 相同)
fwd2_ranks[k] = fwd_pool[(int)((long long)k * pool_size / num_fwds)];

// 路由
int fwd2_slot = fsg * Gr + rg;
c.chain[0] = sender;
c.chain[1] = fwd1_ranks[sender_rgrp];       // rack 子组决定 fwd1
c.chain[2] = fwd2_ranks[fwd2_slot];          // (fwd1 super-group, receiver group) 决定 fwd2
c.chain[3] = receiver;
```
