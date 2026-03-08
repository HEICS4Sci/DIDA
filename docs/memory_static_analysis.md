# DIDA/DA 静态内存占用分析

基于 `DIDA-memperf` 公式模型与 DA 源码的静态分析，按**四类**（初始化数据、进程 local 数据、Output、通信 buffer）列出内存占用及计算公式。单位均为**字节（bytes）**；标量类型来自 `prec_config.inc`：`xb_type`/`axb_type`/`yb_type`/`ayb_type` 均为 **real(4)**，即 **B = 4** 字节。**公式中忽略 halo 区域（H）**，格点维度按 local_nlat×local_nlon 计。

---

## 1. 符号说明


| 符号                                        | 含义                        | 典型来源 / 说明                                                                 |
| ----------------------------------------- | ------------------------- | ------------------------------------------------------------------------- |
| **ens**                                   | 集合成员数（ensemble）           | namelist `svr_ensemble`                                                   |
| **da_nmax**                               | 同化变量层数之和（n 维总长度）        | 仅 `is_da_var(i)==1` 的 `dnn_var_lev(i)` 之和；module_da_parallel 格点维度亦用此符号           |
| **M**                                     | 观测数组上界（MAX_OBS）             | 常量 102400；LETKF 中 yb/dis/rdiaginv/rloc 等维度均为 M                              |
| **O**                                     | 进程局地化半径内观测数（可能 > M）      | 进程交换后的 `obs_ordered%obs_num`；**与 M 无关系**（tmp_gc/tmp_flag 按 O 分配）           |
| **B**                                     | 单元素字节数（real(4)）           | 4                                                                         |
| **local_nlat, local_nlon**                | 单进程纬向/经向格点数（DA 子域）       | 由 `num_lat`、`num_lon`、`da_stride` 等计算；`xed−xst+1`、`yed−yst+1`                             |
| **n_z**                                   | 垂直层数                      | `num_lev`                                                                 |
| **n_var**                                 | 观测变量数                     | 5                                                                         |
| **num_lon, num_lat**（全局）                  | 全局经向/纬向格点数                | namelist；与单进程 local_nlon、local_nlat 区分                                                |
| **num_grids**                             | 全局格点数（3D）                 | **num_lon × num_lat × num_lev**；**num_lon、num_lat** 为全局，与单进程 local_nlon、local_nlat 不同 |
| **obs_num**                               | 观测数（含邻居观测）                | read_obs_mod 中分配用；与 O 区分（O 为交换后局地化内观测数）                                    |
| **dnn_max**                               | DNN 变量层数之和                | `sum(dnn_var_lev)`                                                        |
| **nc_mem**                                | 本进程 NC 成员数                | 由 `svr_ensemble`、`da_group` 划分                                            |
| **num_grids_coupler**                     | DA coupler 中“格点×变量”总数     | **dnn_max × num_lon × num_lat**（全局）                                       |


---

## 2. 按四类划分的内存占用

### 2.1 初始化数据（Perlin）

与初值生成、Perlin 扰动相关的数组；**online_perlin = .true.** 时占用，否则仅部分存在。


| 来源                    | 数组/变量       | 维度/类型                             | 计算公式                | 说明                                   |
| --------------------- | ----------- | --------------------------------- | ------------------- | ------------------------------------ |
| module_da_coupler.F90 | perlin_data | (num_lon×num_lat×dnn_max) real(4) | num_grids_coupler×B | 初值/Perlin 缓冲（**num_lon/num_lat 全局**） |
| perlin_ensemble.F90   | input_field | (num_grids) real(c_float)         | num_grids×B         | 初值场                                  |
| perlin_ensemble.F90   | std_field   | (num_grids) real(c_float)         | num_grids×B         | 标准差场                                 |


**本类合计：**

- **online_perlin = .true.**：  
`M_初始化(Perlin) = num_grids_coupler×B + 2×num_grids×B`
- **online_perlin = .false.**：  
`M_初始化(Perlin) = num_grids_coupler×B`（perlin_data 仍分配用于初值读入；perlin_ensemble 不分配）

---

### 2.2 进程 local 数据（局部格点 + 观测 + 计算）

单进程持有的格点场、观测数据与 LETKF/EnDNN 计算工作数组，不含纯通信缓冲。

**2.2.1 观测相关（read_obs_mod.F90、letkf.F90、obs_make）**

- **符号注意**：**O 与 M 无关系**。M 为观测数组上界常量 MAX_OBS；O 为进程局地化半径内实际观测数（交换后 `obs_ordered%obs_num`），仅用于 tmp_gc/tmp_flag 等按实际数量分配的数组。


| 来源                | 数组/变量                                                                | 维度/类型               | 计算公式                                                | 说明            |
| ----------------- | -------------------------------------------------------------------- | ------------------- | --------------------------------------------------- | ------------- |
| read_obs_mod.F90  | lat, lon, ph, dis_yo, pro_yb, obs_rinv 等                             | 见下表                 | obs_num×(16 + 8×n_z + 16×n_var×n_z + ens×n_var×n_z×B) | 观测列表与观测空间数组   |
| letkf.F90         | yb, dis, rdiaginv, rloc, rloc_no_vertical, obs_lnp, tmp_gc, tmp_flag | (ens,M), (M), (O) 等   | (ens+5)×M×B + 12×O                                    | 观测扰动、R、局地化、临时 |
| letkf_compute.F90 | valid_indices, valid_gc, obslon, obslat, trans, overline_w           | (M), (ens,ens) 等        | 2×M×4 + 2×M×8 + 2×M×B + ens²×B + ens×B                  | 局地化内观测、变换矩阵   |
| letkf_core.F90    | hxens, work2, eivec, pa, work1, eival, rrloc, iwork, work            | (ens,M), (ens,ens) 等，上界 M | 2×ens×M×B + 5×ens²×B + (ens+M)×B                          | LETKF 核心工作阵   |
| letkf_yb.F90      | —                                                                    | —                   | 0                                                   | 无独立大分配        |
| obs_make.F90      | —                                                                    | —                   | 0                                                   | 无大数组          |


**2.2.2 格点与同化计算（module_da_coupler 共用、module_da_parallel、module_da、module_layer、Bin 路径）**


| 来源                         | 数组/变量                                          | 维度/类型                                                            | 计算公式                                                | 说明                                 |
| -------------------------- | ---------------------------------------------- | ---------------------------------------------------------------- | --------------------------------------------------- | ---------------------------------- |
| module_da_coupler.F90      | da_data, result_data                           | (ens, da_nmax, local_nlat, local_nlon) axb_type                                | 2×ens×da_nmax×local_nlat×local_nlon×B                             | 同化变量背景/分析场（忽略 halo）                |
| module_da_coupler.F90      | da_data_mean, result_data_mean                 | (da_nmax, local_nlat, local_nlon) axb_type                                   | 2×da_nmax×local_nlat×local_nlon×B                               | 背景/分析平均                            |
| module_da_coupler.F90      | spread_b, spread_a                             | 同上                                                               | 2×da_nmax×local_nlat×local_nlon×B                               | 背景/分析展宽                            |
| module_da_coupler.F90      | data_to_svr, data_from_svr                     | (mem_num/ens, dnn_max, local_nlat, local_nlon) xb_type                         | mem_num×dnn_max×local_nlat×local_nlon×B + ens×dnn_max×local_nlat×local_nlon×B | 发往/来自 NN 的本地副本                     |
| module_da_coupler.F90      | nc_data, temp_data                             | (num_lon, num_lat, dnn_max, nc_mem), (num_lon, num_lat, dnn_max) | 仅当 nc_mem>0                                         | NC 读入/转换工作区（全局维度由 rank 使用部分）       |
| module_da_coupler.F90（Bin） | bin_data                                       | (dnn_max×local_nlat×local_nlon) axb_type                                     | dnn_max×local_nlat×local_nlon×B                                 | 仅当 .not. da_nc_enabled；单进程 Bin 读缓冲 |
| module_da_coupler.F90（Bin） | bin_recvcounts, bin_displs, bin_all_bounds     | (lsize_da), (4×lsize_da) integer(4)                              | lsize_da×4×2 + 4×lsize_da×4                         | MPI Gather 元数据                     |
| module_da_parallel.F90     | xb, axb, xa, axa                               | (ens, da_nmax, local_nlat, local_nlon) 等                                             | 2×ens×da_nmax×local_nlat×local_nlon×B + 2×da_nmax×local_nlat×local_nlon×B                 | LETKF 格点输入/输出（忽略 halo）             |
| module_da.F90              | u, v, t, ps, w                                 | (local_nlat, local_nlon) real(4)                                             | 5×local_nlat×local_nlon×4                                       | 测试/占位 2D 场                         |
| module_endnn.F90           | color, layer_x/y/lev, layer_proc, dnn_layer_id | 小整数数组                                                            | O(proc_num + layer_num)                             | 层划分元数据，可忽略                         |
| module_layer.F90           | my_grid, upper_grid                            | 单层本进程/上层格点 real                                                  | 本层格点×4 + 上层格点×4（非最顶层）                               | 每层 DNN 格点数据                        |
| module_layer.F90           | my_start, my_length, upper_start, upper_length | (lon_num) integer                                                | O(lon_num + upper_lon_num)                          | MCT 段描述，量级小于格点                     |


**本类合计（公式合并）：**

```
M_进程local = obs_num×(16 + 8×n_z + 16×n_var×n_z + ens×n_var×n_z×B)
            + (3×ens+8)×M×B + 24×M + 6×ens²×B + 2×ens×B + 12×O
            + 2×ens×da_nmax×local_nlat×local_nlon×B + 4×da_nmax×local_nlat×local_nlon×B
            + (mem_num+ens)×dnn_max×local_nlat×local_nlon×B
            + [nc_mem>0: num_lon×num_lat×dnn_max×nc_mem×B + num_grids_coupler×B]
            + [.not. da_nc_enabled: dnn_max×local_nlat×local_nlon×B + lsize_da×4×3]
            + 2×ens×da_nmax×local_nlat×local_nlon×B + 2×da_nmax×local_nlat×local_nlon×B
            + 5×local_nlat×local_nlon×4
            + 每层 (module_layer 格点 + 上层格点)×4 + O(lon_num)
```

---

### 2.3 Output

写 NC 时的临时缓冲，单进程维度。**输出水平维度即单进程子网格**：经度/纬度格点数由 da_output 内根据本进程 (lonids..lonide, latids..latide) 与 lonstep/latstep 计算，**即 local_nlon、local_nlat（或经 stride 约简后的格点数）**；**垂直为输出层数** `(mpas_num_lev - mpas_num_lev_start)/zstep + 1`，**与 dnn_max 无关**。公式中沿用代码变量名 n_lon_out、n_lat_out、n_lev_out 表示单进程实际分配尺寸。


| 来源            | 数组/变量                    | 维度/类型                                        | 计算公式                              | 说明      |
| ------------- | ------------------------ | -------------------------------------------- | --------------------------------- | ------- |
| da_output.F90 | tmp_3d                   | (n_lon_out, n_lat_out, n_lev_out) axb_type   | n_lon_out×n_lat_out×n_lev_out×B   | 3D 输出缓冲 |
| da_output.F90 | tmp_2d                   | (n_lon_out, n_lat_out) axb_type              | n_lon_out×n_lat_out×B             | 2D 输出缓冲 |
| da_output.F90 | tmp_3d_fp32, tmp_2d_fp32 | 同上 real(4)                                   | 仅当 da_nc_force_fp32 且 yb_size==8  | fp32 副本 |
| da_output.F90 | levdeg                   | (n_lev_out) integer                          | n_lev_out×4                       | 输出层索引   |


**本类合计：**

- 默认：`M_Output = (n_lev_out×B + B)×n_lon_out×n_lat_out + n_lev_out×4`
- 若 da_nc_force_fp32 且 yb_size==8：再加 `(n_lev_out×4 + 4)×n_lon_out×n_lat_out`

---

### 2.4 通信 buffer

DA↔NN、DA 内 Gather 等通信专用缓冲；按 **comm_middleware** 分 MCT 与 GT，Bin 路径另有 rank0 汇聚缓冲。

**2.4.1 MCT（comm_middleware == 'mct'）**


| 来源                    | 数组/变量          | 维度/类型               | 计算公式       | 说明          |
| --------------------- | -------------- | ------------------- | ---------- | ----------- |
| module_da_coupler.F90 | recvdata       | (avsize) axb_type   | avsize×B   | MCT 收 DA 格点 |
| module_da_coupler.F90 | recv_nooverlap | (av_nsize) axb_type | av_nsize×B | 无重叠收        |
| module_da_coupler.F90 | nn_data        | (nn_size) axb_type  | nn_size×B  | NN 收/发缓冲    |
| module_da_coupler.F90 | recv_ncdata    | (nc_size) axb_type  | nc_size×B  | NC 收缓冲      |


avsize / av_nsize / nn_size / nc_size = GlobalSegMap_lsize(对应 Map)，量级约为本进程格点×变量×成员相关。

**2.4.2 GT（comm_middleware == 'gt'）**


| 来源                    | 数组/变量                       | 维度/类型                                           | 计算公式                                         | 说明           |
| --------------------- | --------------------------- | ----------------------------------------------- | -------------------------------------------- | ------------ |
| module_da_coupler.F90 | gt_send_data                | (local_nlon, local_nlat, dnn_max, ens) yb_type                | local_nlon×local_nlat×dnn_max×ens×B                        | DA→NN 发送     |
| module_da_coupler.F90 | gt_recv_data_reverse_2stage | 同上                                              | 同上                                           | NN→DA 两阶段收   |
| module_da_coupler.F90 | gt_io_send                  | (num_lon, num_lat, dnn_max, nc_mem) 或 (1,1,1,1) | nc_mem>0 时 num_grids_coupler×nc_mem×B，否则 1×B | 初值/NC 阶段发 NN |
| module_da_coupler.F90 | gt_io_recv                  | (local_nlon, local_nlat, dnn_max, ens) yb_type                | local_nlon×local_nlat×dnn_max×ens×B                        | 初值/NC 阶段收 NN |


**2.4.3 Bin 路径（.not. da_nc_enabled）**


| 来源                    | 数组/变量          | 维度/类型                     | 计算公式                               | 说明                   |
| --------------------- | -------------- | ------------------------- | ---------------------------------- | -------------------- |
| module_da_coupler.F90 | bin_gather_buf | (num_grids_coupler) 或 (1) | rank0: num_grids_coupler×B；其余: 1×B | rank0 全局 Gather 汇聚缓冲 |


**本类合计：**

- **MCT**：`M_通信(MCT) = (avsize + av_nsize + nn_size + nc_size)×B`
- **GT**：`M_通信(GT) = 2×local_nlon×local_nlat×dnn_max×ens×B + [nc_mem>0: num_grids_coupler×nc_mem×B + local_nlon×local_nlat×dnn_max×ens×B；否则 1×B]`
- **Bin**：`M_通信(Bin) = rank0 时 num_grids_coupler×B，否则 0`

---

## 3. 未归入四类的项（需单独考虑）

以下为**初始化阶段临时**或**难以唯一归类**的项，公式中可按“一次性/可忽略”或“按需计入”处理。


| 来源                         | 数组/变量                                                                   | 说明                                                                       | 建议                                   |
| -------------------------- | ----------------------------------------------------------------------- | ------------------------------------------------------------------------ | ------------------------------------ |
| module_da_coupler.F90（MCT） | start_t, length_t, start_n, length_n, start, length, nn_start, length_n | 建 GlobalSegMap/Rearranger 时分配，**建图后释放或复用**，量级 O(num_lev×ylength_max×3) 等 | 不计入常驻四类；若需上界可单列“初始化临时”               |
| module_da_coupler.F90（MCT） | R_DA2ATM                                                                | Router 数组，ATM_COUPLING 时分配；内部为 MCT 路由元数据                                 | 可并入“通信 buffer”或单列 MCT 元数据            |
| module_layer.F90           | my_start, my_length, upper_start, upper_length                          | 每层 MCT 段描述，与 my_grid/upper_grid 配合用于层间通信                                 | 已写在 2.2.2 中，量级小；若严格按“通信”可算入通信 buffer |


**报告**：上述三项中，**start_t/length_t/start_n/length_n 等**在 init 后即释放，不属于常驻“四类”中的任一类，建议在总公式中不计入常驻内存，或单独注明“初始化临时”。**R_DA2ATM** 属 MCT 通信元数据，若希望通信 buffer 严格只含“数据缓冲”可不计入，若含“通信相关分配”则可并入 2.4.1。

**遗漏/多算与符号复查**：  
- **遗漏**：已覆盖 DA/EnDNN/src 下 letkf*.F90、read_obs_mod.F90、obs_make.F90、module_da_coupler.F90、module_da_parallel.F90、module_da.F90、module_endnn.F90、module_layer.F90、perlin_ensemble.F90、da_output.F90。letkf_utils.F90 无 allocatable 大数组；module_endnn_config.F90 仅 dnn_layer_id，已归入 2.2.2。  
- **多算**：module_da_parallel 的 xb/axb/xa/axa（维度 da_nmax）与 module_da_coupler 的 da_data/result_data（维度 da_nmax）为不同数组，不重复；第 4 节「格点参考」仅作参考，若已计 module_da_parallel 则不重复加入总公式。  
- **符号**：M＝观测数组上界 MAX_OBS，O＝进程局地化内观测数（tmp_gc/tmp_flag 按 O），二者无关系；输出水平＝local_nlon×local_nlat（或 stride 约简），输出垂直层数与 dnn_max 无关；num_lon_out/num_lat_out/num_lev_out 已不再单独列符号，输出尺寸见 2.3。

---

## 4. 四类合计与总公式

**按类合计：**

```
M_初始化(Perlin)   = 见 2.1
M_进程local        = 见 2.2 公式
M_Output           = 见 2.3
M_通信             = M_通信(MCT) 或 M_通信(GT)，+ 可选 M_通信(Bin)
```

**DA 总占用（保守上界）：**

```
M_DA ≈ M_初始化(Perlin) + M_进程local + M_Output + M_通信
```

**格点参考（上层 xb/axb/xa/axa，与 module_da_parallel 一致，不重复计）：**

```
M_grid_reference = 2×ens×da_nmax×local_nlat×local_nlon×B + 2×da_nmax×local_nlat×local_nlon×B
```

**总内存估计：**

```
M_overall ≈ M_DA + M_grid_reference
```

（若已将 module_da_parallel 计入 M_进程local，则 M_grid_reference 仅作参考，不重复加。）

---

## 5. 按代码文件索引（便于对照源码）


| 代码文件                   | 所属类                 | 主要数组/公式要点                                                                                                |
| ---------------------- | ------------------- | -------------------------------------------------------------------------------------------------------- |
| letkf.F90              | 进程 local（观测+计算）     | (ens+5)×M×B + 12×O                                                                                         |
| letkf_compute.F90      | 进程 local            | 2×M×4 + 2×M×8 + 2×M×B + ens²×B + ens×B                                                                       |
| letkf_core.F90         | 进程 local            | 2×ens×M×B + 5×ens²×B + (ens+M)×B                                                                               |
| letkf_yb.F90           | 进程 local            | 0                                                                                                        |
| read_obs_mod.F90       | 进程 local（观测）        | obs_num×(16 + 8×n_z + 16×n_var×n_z + ens×n_var×n_z×B)                                                      |
| obs_make.F90           | 进程 local            | 0                                                                                                        |
| module_da_coupler.F90  | 初始化 + 进程 local + 通信 | perlin_data→初始化；da_data/result_data/data_to_svr 等→进程 local；recvdata/nn_data/gt_*→通信；Bin 路径→进程 local + 通信 |
| perlin_ensemble.F90    | 初始化（Perlin）         | 2×num_grids×B（仅 online_perlin）                                                                           |
| module_da_parallel.F90 | 进程 local            | 2×ens×da_nmax×local_nlat×local_nlon×B + 2×da_nmax×local_nlat×local_nlon×B                                                                      |
| module_da.F90          | 进程 local            | 5×local_nlat×local_nlon×4                                                                                            |
| module_endnn.F90       | 进程 local（元数据）       | O(proc_num + layer_num)                                                                                  |
| module_layer.F90       | 进程 local（格点）        | 本层格点×4 + 上层格点×4 + O(lon_num)                                                                             |
| da_output.F90          | Output              | (n_lev_out×B+B)×n_lon_out×n_lat_out + …（输出维度即 local_nlon/local_nlat 与输出层数，与 dnn_max 无关） |


---

## 6. 与 DIDA-memperf 的对应关系

- 上述公式与 `DIDA-memperf/tools/memory_formula.py` 中 `memory_formula(nl, dims)` 一致。
- 输入来自 namelist（及可选 dims）解析得到的 ens, da_nmax, M, O, local_nlat, local_nlon, num_grids, num_grids_coupler, n_z, n_var, dnn_max, da_nmax 等（公式中忽略 halo 区域 H）。**符号**：**M** 为观测数组上界 MAX_OBS；**O** 为进程局地化内观测数（交换后 obs_num），与 M 无关系；read_obs_mod 项用 **obs_num**（含邻居观测数）；输出维度用 local_nlon/local_nlat 及输出层数（与 dnn_max 无关）。
- 输出 JSON 中键为源文件名，值为对应字节数；`_grid_reference` 与 `_params` 仅作参考与复现用。

