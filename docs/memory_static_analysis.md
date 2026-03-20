# DIDA/DA 静态内存占用分析

基于 `DIDA-memperf` 公式模型与 DA 源码的静态分析，按**四类**（初始化数据、进程 local 数据、Output、通信 buffer）列出内存占用及计算公式。单位均为**字节（bytes）**；标量类型来自 `prec_config.inc`：`xb_type`/`axb_type`/`yb_type`/`ayb_type` 均为 **real(4)**，即 **B = 4** 字节。**公式中忽略 halo 区域（H）**，格点维度按 local_nlat×local_nlon 计。

---

## 1. 符号说明


| 符号                         | 含义                    | 典型来源 / 说明                                                                             |
| -------------------------- | --------------------- | ------------------------------------------------------------------------------------- |
| **ens**                    | 集合成员数（ensemble）       | namelist `svr_ensemble`                                                               |
| **da_nmax**                | 同化变量层数之和（n 维总长度）      | 仅 `is_da_var(i)==1` 的 `dnn_var_lev(i)` 之和；module_da_parallel 格点维度亦用此符号                |
| **M**                      | 观测数组上界（MAX_OBS）       | 常量 102400；LETKF 中 yb/dis/rdiaginv/rloc 等维度均为 M                                        |
| **O**                      | 进程局地化半径内观测数（可能 > M）   | 进程交换后的 `obs_ordered%obs_num`；**与 M 无关系**（tmp_gc/tmp_flag 按 O 分配）                      |
| **B**                      | 单元素字节数（real(4)）       | 4                                                                                     |
| **local_nlat, local_nlon** | 单进程纬向/经向格点数（DA 子域）    | 由 `num_lat`、`num_lon`、`da_stride` 等计算；`xed−xst+1`、`yed−yst+1`                         |
| **n_z**                    | 垂直层数                  | `num_lev`                                                                             |
| **n_var**                  | 观测变量数                 | 5                                                                                     |
| **num_lon, num_lat**（全局）   | 全局经向/纬向格点数            | namelist；与单进程 local_nlon、local_nlat 区分                                                |
| **num_grids**              | 全局格点数（3D）             | **num_lon × num_lat × num_lev**；**num_lon、num_lat** 为全局，与单进程 local_nlon、local_nlat 不同 |
| **obs_num**                | 观测数（含邻居观测）            | read_obs_mod 中分配用；与 O 区分（O 为交换后局地化内观测数）                                               |
| **dnn_max**                | DNN 变量层数之和            | `sum(dnn_var_lev)`                                                                    |
| **nc_mem**                 | 本进程 NC 成员数            | 由 `svr_ensemble`、`da_group` 划分                                                        |
| **num_grids_coupler**      | DA coupler 中“格点×变量”总数 | **dnn_max × num_lon × num_lat**（全局）                                                   |
| **local_grids**（通信 MCT）  | MCT 通信 buffer 中 nn_data 用 | **local_nlat × local_nlon × dnn_max**（单进程 coupler 格点×变量层数）；其余章节 local_grids 多为 local_nlat×local_nlon |


---

## 2. 按四类划分的内存占用

### 2.1 初始化数据（Perlin / NC）

与初值生成相关的数组：**online_perlin_enabled** 时分配 perlin_data 与 perlin_ensemble；**nc_mem > 0** 时分配 nc_data、temp_data，用于从离线 NC/Bin 读入初值（或 Perlin 时填 nc_data(,,,1)）。


| 来源                    | 数组/变量       | 维度/类型                                        | 计算公式                       | 说明                                                             |
| --------------------- | ----------- | -------------------------------------------- | -------------------------- | -------------------------------------------------------------- |
| module_da_coupler.F90 | perlin_data | (num_lon×num_lat×dnn_max) real(4)            | num_grids_coupler×B        | **仅 online_perlin_enabled** 时分配；初值/Perlin 缓冲                   |
| perlin_ensemble.F90   | input_field | (num_grids) real(c_float)                    | num_grids×B                | 仅 online_perlin_enabled 时分配；初值场                                |
| perlin_ensemble.F90   | std_field   | (num_grids) real(c_float)                    | num_grids×B                | 仅 online_perlin_enabled 时分配；标准差场                               |
| module_da_coupler.F90 | nc_data     | (num_lon, num_lat, dnn_max, nc_mem) axb_type | num_grids_coupler×nc_mem×B | **nc_mem>0 时分配**，归入初始化；非 online_perlin_enabled 时从离线 NC/Bin 读初值 |
| module_da_coupler.F90 | temp_data   | (num_lon, num_lat, dnn_max) real(4)          | num_grids_coupler×B        | 同上；Bin 读入工作区                                                   |


**本类合计：**

- **online_perlin_enabled = .true.**：  
`M_初始化 = num_grids_coupler×B + 2×num_grids×B`；若 **nc_mem > 0** 另加 `num_grids_coupler×nc_mem×B + num_grids_coupler×B`（nc_data + temp_data）
- **online_perlin_enabled = .false.** 且 **nc_mem > 0**：  
`M_初始化 = num_grids_coupler×nc_mem×B + num_grids_coupler×B`（nc_data + temp_data，从离线 NC/Bin 读初值）
- 其他（init_from_nn 或 nc_mem=0 且非 Perlin）：初始化类无上述大数组或仅部分存在

**本类估算（主要量）**：**全局格点数** num_grids、num_grids_coupler 主导；与 M、O 无关；与 **集合数** nc_mem 相关（nc_data 为 num_grids_coupler×nc_mem×B）。量级约 O(num_grids_coupler×B) 或 O(num_grids_coupler×nc_mem×B)。

**本类内存需求和：**

```
M_初始化 = 5xnum_gridsxB
```

---

### 2.2 进程 local 数据

单进程持有的格点场、观测数据与 LETKF 计算工作数组，不含纯通信缓冲。按 **局部格点数据**、**观测**、**LETKF 计算数据** 三类分别列出并给出各类内存需求和。

---

**2.2.1 局部格点数据**


| 来源                     | 数组/变量                                          | 维度/类型                                                  | 计算公式                                                                      | 说明                     |
| ---------------------- | ---------------------------------------------- | ------------------------------------------------------ | ------------------------------------------------------------------------- | ---------------------- |
| module_da_coupler.F90  | da_data, result_data                           | (ens, da_nmax, local_nlat, local_nlon) axb_type        | 2×ens×da_nmax×local_nlat×local_nlon×B                                     | 同化变量背景/分析场（忽略 halo）    |
| module_da_coupler.F90  | da_data_mean, result_data_mean                 | (da_nmax, local_nlat, local_nlon) axb_type             | 2×da_nmax×local_nlat×local_nlon×B                                         | 背景/分析平均                |
| module_da_coupler.F90  | spread_b, spread_a                             | 同上                                                     | 2×da_nmax×local_nlat×local_nlon×B                                         | 背景/分析展宽                |
| module_da_coupler.F90  | data_to_svr, data_from_svr                     | (mem_num/ens, dnn_max, local_nlat, local_nlon) xb_type | ens×dnn_max×local_nlat×local_nlon×B + ens×dnn_max×local_nlat×local_nlon×B | 发往/来自 NN 的本地副本         |
| module_da_parallel.F90 | xb, axb, xa, axa                               | (ens, da_nmax, local_nlat, local_nlon) 等               | 2×ens×da_nmax×local_nlat×local_nlon×B + 2×da_nmax×local_nlat×local_nlon×B | LETKF 格点输入/输出（忽略 halo） |
| module_endnn.F90       | color, layer_x/y/lev, layer_proc, dnn_layer_id | 小整数数组                                                  | O(proc_num + layer_num)                                                   | 层划分元数据，可忽略             |
| module_layer.F90       | my_grid, upper_grid                            | 单层本进程/上层格点 real                                        | 本层格点×4 + 上层格点×4（非最顶层）                                                     | 每层 DNN 格点数据            |
| module_layer.F90       | my_start, my_length, upper_start, upper_length | (lon_num) integer                                      | O(lon_num + upper_lon_num)                                                | MCT 段描述，量级小于格点         |


**本类内存需求和：**

```
M_局部格点 = 2×ens×da_nmax×local_nlat×local_nlon×B + 4×da_nmax×local_nlat×local_nlon×B
           + 2ens×dnn_max×local_nlat×local_nlon×B
           + 2×ens×da_nmax×local_nlat×local_nlon×B + 2×da_nmax×local_nlat×local_nlon×B
           + 每层 (module_layer 格点 + 上层格点)×4 + O(lon_num)
          ≈ 6(ens+1)xlocal_gridsxB
```

---

**2.2.2 观测**

- **符号注意**：**O 与 M 无关系**。M 为观测数组上界常量 MAX_OBS；O 为进程局地化半径内实际观测数（交换后 `obs_ordered%obs_num`），仅用于 tmp_gc/tmp_flag 等按实际数量分配的数组。


| 来源                | 数组/变量                                                                | 维度/类型                    | 计算公式                                            | 说明             |
| ----------------- | -------------------------------------------------------------------- | ------------------------ | ----------------------------------------------- | -------------- |
| read_obs_mod.F90  | lat, lon, ph, dis_yo, pro_yb, obs_rinv 等                             | 见下表                      | O×(16 + 8×n_z + 16×n_var×n_z + ens×n_var×n_z×B) | 观测列表与观测空间数组    |
| letkf.F90         | yb, dis, rdiaginv, rloc, rloc_no_vertical, obs_lnp, tmp_gc, tmp_flag | (ens,M), (M), (O) 等      | (ens+5)×M×B + 12×O                              | 观测扰动、R、局地化、临时  |
| letkf_compute.F90 | valid_indices, valid_gc                                              | (M) integer, (M) real(8) | M×4 + M×8                                       | 局地化内有效观测索引与 GC |
| letkf_yb.F90      | —                                                                    | —                        | 0                                               | 无独立大分配         |
| obs_make.F90      | —                                                                    | —                        | 0                                               | 无大数组           |


**本类内存需求和：**

```
M_观测 = O×(16 + 8×n_z + 16×n_var×n_z + ens×n_var×n_z×B)
       + (ens+5)×M×B + 12×O
       + M×4 + M×8
       ≈ 
```

---

**2.2.3 LETKF 计算数据（compute + core）**


| 来源                | 数组/变量                                                     | 维度/类型                     | 计算公式                             | 说明          |
| ----------------- | --------------------------------------------------------- | ------------------------- | -------------------------------- | ----------- |
| letkf_compute.F90 | trans, overline_w                                         | (ens,ens), (ens)          | ens²×B + ens×B                   | 局地化内变换矩阵与权重 |
| letkf_core.F90    | hxens, work2, eivec, pa, work1, eival, rrloc, iwork, work | (ens,M), (ens,ens) 等，上界 M | 2×ens×M×B + 5×ens²×B + (ens+M)×B | LETKF 核心工作阵 |


**本类内存需求和：**

```
M_LETKF计算 = ens²×B + ens×B
            + 2×ens×M×B + 5×ens²×B + (ens+M)×B
```

---

**2.2 进程 local 合计：**

```
M_进程local = M_局部格点 + M_观测 + M_LETKF计算
```

---

### 2.3 Output

写结果时的临时缓冲，按输出格式分两支：**NC 格式**（da_nc_enabled）与 **Bin 格式**（.not. da_nc_enabled）。输出水平维度与符号表一致：n_lon_out、n_lat_out（≤ local_nlon、local_nlat），n_lev_out 与 dnn_max 无关。

**2.3.1 NC 格式输出（da_nc_enabled）**


| 来源            | 数组/变量                    | 维度/类型                                      | 计算公式                             | 说明      |
| ------------- | ------------------------ | ------------------------------------------ | -------------------------------- | ------- |
| da_output.F90 | tmp_3d                   | (n_lon_out, n_lat_out, n_lev_out) axb_type | n_lon_out×n_lat_out×n_lev_out×B  | 3D 输出缓冲 |
| da_output.F90 | tmp_2d                   | (n_lon_out, n_lat_out) axb_type            | n_lon_out×n_lat_out×B            | 2D 输出缓冲 |
| da_output.F90 | tmp_3d_fp32, tmp_2d_fp32 | 同上 real(4)                                 | 仅当 da_nc_force_fp32 且 yb_size==8 | fp32 副本 |
| da_output.F90 | levdeg                   | (n_lev_out) integer                        | n_lev_out×4                      | 输出层索引   |


**2.3.2 Bin 格式输出（.not. da_nc_enabled）**


| 来源                    | 数组/变量                                      | 维度/类型                                    | 计算公式                               | 说明                                  |
| --------------------- | ------------------------------------------ | ---------------------------------------- | ---------------------------------- | ----------------------------------- |
| module_da_coupler.F90 | bin_data                                   | (dnn_max×local_nlat×local_nlon) axb_type | dnn_max×local_nlat×local_nlon×B    | 单进程 Bin 写缓冲（输出/初值读入共用）              |
| module_da_coupler.F90 | bin_recvcounts, bin_displs, bin_all_bounds | (lsize_da), (4×lsize_da) integer(4)      | lsize_da×4×2 + 4×lsize_da×4        | Bin 分支 MPI Gather 元数据（输出/初值 Gather） |
| module_da_coupler.F90 | bin_gather_buf                             | (num_grids_coupler) 或 (1)                | rank0: num_grids_coupler×B；其余: 1×B | rank0 全局 Gather 汇聚缓冲（输出/初值写 Bin 用）  |


**本类合计：**

- **NC 格式**：`M_Output(NC) = (n_lev_out×B + B)×n_lon_out×n_lat_out + n_lev_out×4`；若 da_nc_force_fp32 且 yb_size==8 再加 `(n_lev_out×4 + 4)×n_lon_out×n_lat_out`
- **Bin 格式**：`M_Output(Bin) = dnn_max×local_nlat×local_nlon×B + lsize_da×4×2 + 4×lsize_da×4 + [rank0: num_grids_coupler×B；其余: 1×B]`（bin_data + bin_recvcounts/bin_displs/bin_all_bounds + bin_gather_buf）
- 实际占用取其一：`M_Output = M_Output(NC)` 或 `M_Output(Bin)`，由 da_nc_enabled 决定

**本类估算（主要量）**：**NC 分支**由 n_lon_out×n_lat_out×n_lev_out 主导，与 M、O、集合数无直接关系；**Bin 分支**由 **局部格点数** local_nlat×local_nlon×dnn_max 主导。

```
M_输出 = local_gridsxB ( + num_grids x B [bin输出] )
```

---

### 2.4 通信 buffer

DA↔NN、DA 内 Gather 等通信专用缓冲；按 **comm_middleware** 分 MCT 与 GT，Bin 路径另有 rank0 汇聚缓冲。

**2.4.1 MCT（comm_middleware == 'mct'）**


| 来源                    | 数组/变量          | 维度/类型               | 近似计算公式                              | 说明          |
| --------------------- | -------------- | ------------------- | ----------------------------------- | ----------- |
| module_da_coupler.F90 | recvdata       | (avsize) axb_type   | num_lev×local_nlat×local_nlon×ens×B | MCT 收 DA 格点 |
| module_da_coupler.F90 | recv_nooverlap | (av_nsize) axb_type | num_lev×local_nlat×local_nlon×ens×B | 无重叠收        |
| module_da_coupler.F90 | nn_data        | (nn_size) axb_type  | local_grids×ens×B                   | NN 收/发缓冲（local_grids = local_nlat×local_nlon×dnn_max） |
| module_da_coupler.F90 | recv_ncdata    | (nc_size) axb_type  | num_grids_coupler×B                   | NC 收缓冲（仅 nc_mem>0 的 rank）      |

**2.4.1.1 近似公式与精确来源**

- **recvdata / recv_nooverlap**：精确值为 `GlobalSegMap_lsize(DA_GSMap/DA_N_GSMap, MPI_DA_GROUP)×B`（带/无 halo 的 DA 格点×ens）。**近似**：二者均取 **num_lev×local_nlat×local_nlon×ens×B**（忽略 halo 与周期边界差异）。
- **nn_data**：精确值为 `GlobalSegMap_lsize(DA_NN_MAP, MPI_DA_GROUP)×B`，量纲为 mem_num×local_nlat×local_nlon×dnn_max。**近似**：**local_grids×ens×B**，其中 **local_grids = local_nlat×local_nlon×dnn_max**（coupler 语境下局部格点×变量层数）。
- **recv_ncdata**：精确值为 `GlobalSegMap_lsize(NC_MAP, MPI_DA_GROUP)×B`，**仅 nc_mem>0 的 rank 非零**。**近似**：**num_grids_coupler×B**（num_lon×num_lat×dnn_max，与 nc_data 单成员同形）。**M_MCT_buffer 中已含此项**（见 2.4.1.2）（见下节合计）。

**2.4.1.2 MCT buffer（合并：通信数组 + AttrVect 常驻 + Rearranger 临时）**

以下合并 coupler 显式分配的通信数组、init_da_coupler 中 4 个 AttrVect 常驻内存、以及 Rearranger_rearrange 内部临时 buffer，统一为 **M_MCT_buffer**。符号：**avsize** / **av_nsize** 见 2.4.1.1（近似 num_lev×local_nlat×local_nlon×ens）；**nn_size** ≈ ens×local_nlat×local_nlon×dnn_max；**nc_size**（仅 nc_mem>0）≈ nc_mem×num_lon×num_lat×dnn_max；**n_var** = dnn_var_name 中变量个数（= len(dnn_var_lev)）。

**(1) 常驻：coupler 通信数组 + AttrVect**

| 项 | 来源 | 大小（字节） |
|----|------|----------------|
| recvdata | module_da_coupler | avsize×B |
| recv_nooverlap | module_da_coupler | av_nsize×B |
| nn_data | module_da_coupler | nn_size×B |
| recv_ncdata | module_da_coupler（nc_mem>0） | nc_size×B |
| DA_AV | AttrVect_init(rList=dnn_var_name, lsize=avsize) | avsize×n_var×B |
| DA_AV_N | AttrVect_init(rList=dnn_var_name, lsize=av_nsize) | av_nsize×n_var×B |
| DA_AV_NN | AttrVect_init(rList="val", lsize=nn_size) | nn_size×B |
| NC_AV | AttrVect_init(rList="val", lsize=nc_size)（nc_mem>0） | nc_size×B |

**(2) 峰值（可选）：Rearranger_rearrange 内部临时**

在 `m_Rearranger.F90::rearrange_` 内按次 allocate：RSendBuf(av_nsize×numr×B)、RRecvBuf(avsize×numr×B)，numr = n_var；子程序结束前 deallocate。可选 SourceAvtmp(av_nsize×numr×B) 当 Sendunordered 时。合计约 **(av_nsize+avsize)×n_var×B**（+ 可选一份 av_nsize×n_var×B）。

**单进程 MCT buffer 合计（字节）：**

- **常驻**（用于 calc_mem 与总公式）：
```
M_MCT_buffer = (avsize + av_nsize)×(1 + n_var)×B + 2×nn_size×B + [nc_mem>0: 2×nc_size×B]
             ≈ 2×num_lev×local_nlat×local_nlon×ens×(1+n_var)×B
               + 2×ens×local_nlat×local_nlon×dnn_max×B
               + [nc_mem>0: 2×nc_mem×num_lon×num_lat×dnn_max×B]
```

- **峰值**（可选，与 RES 跃升对照）：常驻 + **(av_nsize+avsize)×n_var×B**（+ 可选 SourceAvtmp）。

示例（fuxi-153，num_lev=13，local_nlat×local_nlon≈25312，ens=153，n_var=10，dnn_max=70，B=4，nc_mem=0）：  
常驻 ≈ 2×13×25312×153×(1+10)×4 + 2×153×25312×70×4 ≈ **14.4 GB + 2.2 GB ≈ 16.6 GB/进程**；峰值再加 Rearranger 临时约 4 GB，可达 **约 20 GB/进程**。

**2.4.2 GT（comm_middleware == 'gt'）**


| 来源                    | 数组/变量                       | 维度/类型                                           | 计算公式                                         | 说明           |
| --------------------- | --------------------------- | ----------------------------------------------- | -------------------------------------------- | ------------ |
| module_da_coupler.F90 | gt_send_data                | (local_nlon, local_nlat, dnn_max, ens) yb_type  | local_nlon×local_nlat×dnn_max×ens×B          | DA→NN 发送     |
| module_da_coupler.F90 | gt_recv_data_reverse_2stage | 同上                                              | 同上                                           | NN→DA 两阶段收   |
| module_da_coupler.F90 | gt_io_send                  | (num_lon, num_lat, dnn_max, nc_mem) 或 (1,1,1,1) | nc_mem>0 时 num_grids_coupler×nc_mem×B，否则 1×B | 初值/NC 阶段发 NN |
| module_da_coupler.F90 | gt_io_recv                  | (local_nlon, local_nlat, dnn_max, ens) yb_type  | local_nlon×local_nlat×dnn_max×ens×B          | 初值/NC 阶段收 NN |


**本类合计：**

- **MCT**：采用合并后的 **M_MCT_buffer**（见 2.4.1.2），含 recvdata/recv_nooverlap/nn_data/recv_ncdata 与 4 个 AttrVect 常驻。
- **GT**：`M_通信(GT) = 2×local_nlon×local_nlat×dnn_max×ens×B + [nc_mem>0: num_grids_coupler×nc_mem×B + local_nlon×local_nlat×dnn_max×ens×B；否则 1×B]`

```
M_MCT_buffer = 2×num_lev×local_nlat×local_nlon×ens×(1+n_var)×B + 2×ens×local_nlat×local_nlon×dnn_max×B + [nc_mem>0: 2×nc_mem×num_lon×num_lat×dnn_max×B]
M_通信_GT    = 2ens×local_grids×B + num_grids×B
```

---

## 3. 未归入四类的项（忽略）

以下为**初始化阶段临时**或**难以唯一归类**的项，公式中可按“一次性/可忽略”或“按需计入”处理。


| 来源                         | 数组/变量                                                                   | 说明                                                                       | 建议                                   |
| -------------------------- | ----------------------------------------------------------------------- | ------------------------------------------------------------------------ | ------------------------------------ |
| module_da_coupler.F90（MCT） | start_t, length_t, start_n, length_n, start, length, nn_start, length_n | 建 GlobalSegMap/Rearranger 时分配，**建图后释放或复用**，量级 O(num_lev×ylength_max×3) 等 | 不计入常驻四类；若需上界可单列“初始化临时”               |
| module_da_coupler.F90（MCT） | R_DA2ATM                                                                | Router 数组，ATM_COUPLING 时分配；内部为 MCT 路由元数据                                 | 可并入“通信 buffer”或单列 MCT 元数据            |
| module_layer.F90           | my_start, my_length, upper_start, upper_length                          | 每层 MCT 段描述，与 my_grid/upper_grid 配合用于层间通信                                 | 已写在 2.2.1 中，量级小；若严格按“通信”可算入通信 buffer |


**报告**：上述三项中，**start_t/length_t/start_n/length_n 等**在 init 后即释放，不属于常驻“四类”中的任一类，建议在总公式中不计入常驻内存，或单独注明“初始化临时”。**R_DA2ATM** 属 MCT 通信元数据，若希望通信 buffer 严格只含“数据缓冲”可不计入，若含“通信相关分配”则可并入 2.4.1。

**遗漏/多算与符号复查**：  

- **遗漏**：已覆盖 DA/EnDNN/src 下 letkf*.F90、read_obs_mod.F90、obs_make.F90、module_da_coupler.F90、module_da_parallel.F90、module_da.F90、module_endnn.F90、module_layer.F90、perlin_ensemble.F90、da_output.F90。letkf_utils.F90 无 allocatable 大数组；module_endnn_config.F90 仅 dnn_layer_id，已归入 2.2.1。  
- **多算**：module_da_parallel 的 xb/axb/xa/axa 与 module_da_coupler 的 da_data/result_data 为不同数组，不重复；nc_data、temp_data 仅计入 2.1 初始化；bin_data、bin_recvcounts/bin_displs/bin_all_bounds、bin_gather_buf 仅计入 2.3 Output（Bin 分支），不计入 2.2 进程 local；bin_gather_buf 在 2.4.3 仅作列出，不重复计入总公式。第 4 节「格点参考」仅作参考，若已计 module_da_parallel 则不重复加。  
- **符号**：M＝观测数组上界 MAX_OBS，O＝进程局地化内观测数（tmp_gc/tmp_flag 按 O），二者无关系；输出维度见符号表 n_lon_out、n_lat_out、n_lev_out。

---

## 4. 四类合计与总公式

**按类合计：**

```
M_初始化           = 5×num_grids×B
M_局部格点         = (4×ens×da_nmax + 6×da_nmax + 2×ens×dnn_max)×local_2d×B   （local_2d = local_nlat×local_nlon）
M_观测             ≈ ens×O×B×da_nmax + ((ens+5)B+12)M
M_LETKF计算        ≈ 6ens²×B + 2ens×M×B
M_输出             = local_grids×B ( + num_grids×B [bin输出] )
M_MCT_buffer       = 2×num_lev×local_nlat×local_nlon×ens×(1+n_var)×B + 2×ens×local_nlat×local_nlon×dnn_max×B + [nc_mem>0: 2×nc_mem×num_lon×num_lat×dnn_max×B]
M_通信_GT          = 2×ens×local_grids×B + num_grids×B
```

（MCT 时通信项取 **M_MCT_buffer**（2.4.1.2 合并）；**M_局部格点** 使用 **local_2d = local_nlat×local_nlon** 与各插桩数组逐项对应。）

**总内存估计：**

- **comm_middleware = 'gtc'** 时，通信项取 **M_MCT_buffer**（含 recvdata/recv_nooverlap/nn_data/recv_ncdata 与 4 个 AttrVect 常驻）：
```
M_overall(MCT)
= 5×num_grids×B + ( + num_grids×B [bin输出] )
+ (4×ens×da_nmax + 6×da_nmax + 2×ens×dnn_max)×local_2d×B
+ 2×num_lev×local_nlat×local_nlon×ens×(1+n_var)×B + 2×ens×local_nlat×local_nlon×dnn_max×B + [nc_mem>0: 2×nc_mem×num_lon×num_lat×dnn_max×B]
+ 6ens²×B + (3ensB+5B+12)M + ens×O×B×da_nmax
```

- **comm_middleware = 'gtc'** 时，通信项取 **M_通信_GT**（原公式）：
```
M_overall(GT)
= 5×num_grids×B ( + num_grids×B [GT IO] ) + ( + num_grids×B [bin输出] )
+ (8ens+7)×local_grids×B
+ 6ens²×B + (3ensB+5B+12)M + ens×O×B×da_nmax
```

---

## 5. 按代码文件索引（便于对照源码）


| 代码文件                   | 所属类                                    | 主要数组/公式要点                                                                                                                                                                                     |
| ---------------------- | -------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| letkf.F90              | 进程 local（观测）                           | (ens+5)×M×B + 12×O                                                                                                                                                                            |
| letkf_compute.F90      | 进程 local（观测 + LETKF计算）                 | 观测：valid_indices/valid_gc M×4+M×8；LETKF计算：trans/overline_w ens²×B+ens×B                                                                                                                       |
| letkf_core.F90         | 进程 local（LETKF计算）                      | 2×ens×M×B + 5×ens²×B + (ens+M)×B                                                                                                                                                              |
| letkf_yb.F90           | 进程 local（观测）                           | 0                                                                                                                                                                                             |
| read_obs_mod.F90       | 进程 local（观测）                           | obs_num×(16 + 8×n_z + 16×n_var×n_z + ens×n_var×n_z×B)                                                                                                                                         |
| obs_make.F90           | 进程 local（观测）                           | 0                                                                                                                                                                                             |
| module_da_coupler.F90  | 初始化 + 进程 local（局部格点）+ Output(Bin) + 通信 | 初始化：perlin_data、nc_data、temp_data；局部格点：da_data/result_data/data_to_svr 等；Output(Bin)：bin_data、bin_recvcounts/bin_displs/bin_all_bounds、bin_gather_buf；通信：recvdata/nn_data/gt_*、bin_gather_buf |
| perlin_ensemble.F90    | 初始化（Perlin）                            | 2×num_grids×B（仅 online_perlin_enabled）                                                                                                                                                        |
| module_da_parallel.F90 | 进程 local（局部格点）                         | 2×ens×da_nmax×local_nlat×local_nlon×B + 2×da_nmax×local_nlat×local_nlon×B                                                                                                                     |
| module_da.F90          | 进程 local（局部格点）                         | 5×local_nlat×local_nlon×4                                                                                                                                                                     |
| module_endnn.F90       | 进程 local（局部格点，元数据）                     | O(proc_num + layer_num)                                                                                                                                                                       |
| module_layer.F90       | 进程 local（局部格点）                         | 本层格点×4 + 上层格点×4 + O(lon_num)                                                                                                                                                                  |
| da_output.F90          | Output（NC）                             | (n_lev_out×B+B)×n_lon_out×n_lat_out + n_lev_out×4（NC 格式输出缓冲）                                                                                                                                  |

---

## 6. 估算与实际 RES 差异说明

`calc_mem.py` 给出的是**单 DA 进程**的静态上界估计（约 14–15 GB 量级，随 namelist 与 O/M 变化）。实际观测到的 **RES 明显更大（如 32 GB 以上）** 时，常见原因如下。

### 6.1 公式未覆盖或保守的项

| 原因 | 说明 | 量级参考 |
|------|------|----------|
| **obs_num 与 O 不一致** | `calc_mem` 中 M_观测 使用 **O**（局地化半径内观测数，如 14365）。而 **read_obs_mod** 中 lat/lon/ph、dis_yo、**pro_yb**、obs_rinv、randn_3d 等按 **obs_num** 分配；obs_num 常为“本进程总观测数”或“交换前观测数”，可能远大于 O。若 obs_num ≈ 5×10⁴～10⁵，仅 pro_yb 一项即可多出约 2～6 GB。 | 视 obs_num 比 O 大多少，可多出数 GB |
| **halo 未计入** | 公式中**忽略 halo**，格点按 local_nlat×local_nlon 计。实际 xb/axb/xa/axa 等为 `(1-halo:nlat+halo, 1-halo:nlon+halo)`，单进程格点数约增加 10%～25%。 | M_局部格点 的 10%～25% |
| **栈上数组** | letkf_run 中 yb(ens,M)、dis/rdiaginv/rloc 等，letkf_compute 中 valid_indices(M)、valid_gc(M)、trans/overline_w/evd_mat 等为**栈上**分配，未在公式中逐项计入。 | 约 0.1～0.2 GB |
| **Fuxi/Python 进程** | **calc_mem 只估 DA 进程**。若 RES 来自 **ai_use_python=.true.** 的 Fuxi 推理进程，则未包含模型权重、激活、PyTorch 等，单进程可达十 GB 级。 | 不估，视模型与 batch 而定 |

### 6.2 观测到的 32 GB 是哪个对象？

- **若是单 DA 进程的 RES**：14.7 + obs_num 导致多出的 2～6 GB + halo 约 1～2 GB + 栈与碎片，可到 18～24 GB；若 read_obs 的 obs_num 很大（如接近 M 或全局观测数），再叠加 MCT/库等，达到 32 GB 量级是可能的。
- **若是单节点总 RES**：若该节点跑 2 个 DA 进程，2×14.7 ≈ 29 GB，再加 halo、obs、栈和系统/库，超过 32 GB 属正常。

### 6.3 建议

1. **统一口径**：确认 32 GB 是**单进程 RES** 还是**单节点总 RES**；若是节点，记录该节点上的 MPI 进程数。
2. **核对 obs_num**：在 log 中确认 `[read_obs_mod] obs_num=` 或 `obs_ordered%obs_num` 的数值；若远大于当前传入的 **O**，应用实际 obs_num 重算 M_观测（或增加 `--O` 到接近 obs_num 做上界估计）。
3. **Fuxi 进程**：若 32 GB 来自 Python/Fuxi 进程，需单独估该进程（模型+推理），与 calc_mem 的 DA 估计分开看。

---

## 7. MCT 库（AttrVect / Rearranger / Transfer / Router）内存泄漏检查

对 **data/DIDA/LIB/MCT** 下 AttrVect、Rearranger、MCT Send/Recv（Transfer）、Router 等模块的 allocate/deallocate 与 init/clean 对应关系做了逐项核对，结论如下。

### 7.1 结论概览

| 模块 | 结论 | 说明 |
|------|------|------|
| **AttrVect** | 无泄漏 | `init_` 仅分配 `iAttr/rAttr`，`clean_` 中在 `associated` 下统一 deallocate；所有调用方（GeneralGrid、SpatialIntegral、Transfer、Rearranger、SparseMatrix 等）在临时 AttrVect 使用后均调用 `AttrVect_clean`。 |
| **Rearranger** | 无泄漏 | `clean_` 依次 `Router_clean(SendRouter/RecvRouter)`、`deallocate(LocalPack)`。`rearrange_` 内分配的 ISendBuf/IRecvBuf/RSendBuf/RRecvBuf 及临时 `SourceAvtmp` 均在子程序末尾同一路径 deallocate / AttrVect_clean。 |
| **Transfer (MCT_Send/MCT_Recv)** | 正常使用下无泄漏 | `isend_`/`irecv_` 分配的 `Rout%ip1(proc)%pi`、`Rout%rp1(proc)%pr` 在 `waitsend_`/`waitrecv_` 中释放。阻塞接口 `send_`/`recv_` 内部会调用 wait，故成对使用无泄漏。 |
| **Router** | 存在一类潜在泄漏（见下） | `Router_clean` 只做 `deallocate(Rout%ip1, Rout%rp1)`；`ip1/rp1` 为 **pointer** 数组，其元素内的 `pi`/`pr` 由 Transfer 在 isend/irecv 时 allocate，**不会**随数组 deallocate 自动释放。若在**未调用 waitsend/waitrecv** 的情况下调用 `Router_clean`，这些 buffer 会泄漏。 |

### 7.2 AttrVect

- **分配**：`m_AttrVect.F90::init_` 中 `allocate(aV%iAttr(nIA,n), aV%rAttr(nRA,n))`。
- **释放**：`clean_` 中在 `associated(aV%iAttr)` / `associated(aV%rAttr)` 下分别 `deallocate(aV%iAttr)`、`deallocate(aV%rAttr)`，且先处理 List 再处理数组，无遗漏。
- **临时 AttrVect**：`m_Transfer.F90::isend_` 中若 `unordered` 会 `AttrVect_init(aVtmp,...)` 并在末尾 `AttrVect_clean(aVtmp)`；`m_Rearranger.F90::rearrange_` 中若 `Sendunordered` 会 `AttrVect_init(SourceAvtmp,...)` 并在末尾 `AttrVect_clean(SourceAvtmp)`。其他模块（SpatialIntegral、MatAttrVectMul、AttrVectComms、Accumulator、SparseMatrix 等）均在临时 AV 用后调用 `AttrVect_clean`。
- **exportIAttr/exportRAttr**：当调用方未提供已分配的 `outVect` 时，子程序内 `allocate(outVect(myLsize))`，内存**由调用方负责**在外部 deallocate，属接口约定而非库内泄漏。

### 7.3 Rearranger

- **init_**：先 `Router_init_map_i8(SendRouter/RecvRouter)`，再根据是否“自收自发”分配 `LocalPack` 或临时数组并写入 SendRouter/RecvRouter 的 seg 信息，临时数组在写完后均 `deallocate`；无“提前 return 导致 Router 或临时数组未释放”的分支。
- **clean_**：依次 `Router_clean(SendRouter)`、`Router_clean(RecvRouter)`、`deallocate(ReArr%LocalPack)`（若 associated），无遗漏。
- **rearrange_**：仅在入口处可能 `AttrVect_init(SourceAvtmp,...)`（Sendunordered 时）；中间分配 `ISendBuf/IRecvBuf/RSendBuf/RRecvBuf`；出口前统一 `AttrVect_clean(SourceAvtmp)`（若 Sendunordered）并 `deallocate(ISendBuf, IRecvBuf, RSendBuf, RRecvBuf)`。错误路径均为 `call die(...)` 终止进程，无“静默 return 不释放”的分支。

### 7.4 Transfer（MCT Send/Recv）

- **isend_**：为每个 proc 分配 `Rout%ip1(proc)%pi`、`Rout%rp1(proc)%pr`；**waitsend_** 中在 MPI_WAITALL 后对每个 proc 执行 `deallocate(Rout%ip1(proc)%pi)`、`deallocate(Rout%rp1(proc)%pr)`。阻塞 **send_** 内部调用 `waitsend_(Rout)`，故正常成对使用无泄漏。
- **irecv_** / **waitrecv_**：同理，recv 侧 buffer 在 `waitrecv_` 中释放，**recv_** 内部调用 `waitrecv_`。

### 7.5 Router 与潜在泄漏

- **Router 类型**：`ip1`、`rp1` 为 `type(iptr)/type(rptr)` 的 **pointer** 数组，其元素为 `integer,dimension(:),pointer::pi` 与 `real,dimension(:),pointer::pr`。在 Fortran 中，`deallocate(Rout%ip1)` 只释放“指针数组”本身，**不会**自动释放各 `ip1(proc)%pi` 所指向的已分配内存。
- **实际分配点**：`Rout%ip1(proc)%pi`、`Rout%rp1(proc)%pr` 的 allocate 发生在 **m_Transfer** 的 `isend_`/`irecv_` 中；释放发生在 **m_Transfer** 的 `waitsend_`/`waitrecv_` 中。
- **潜在问题**：若应用先调用 **isend** 或 **irecv**，在**未**调用 **waitsend** / **waitrecv** 的情况下就调用 **Router_clean**，则 Transfer 在 isend/irecv 中分配的那些 buffer 将永远不会被释放（Router_clean 不负责、也无法通过 deallocate(Rout%ip1,Rout%rp1) 释放它们）。
- **DIDA 当前用法**：DA/EnDNN 与 NN coupler 均使用 **MCT_Send => send**、**MCT_Recv => recv**（阻塞接口），内部会完成 wait，因此在调用 `Router_clean` 时这些 buffer 已释放，**当前无此泄漏**。
- **建议**：若希望库在“误用”时也不泄漏，可在 **Router_clean** 中、在 `deallocate(Rout%ip1, Rout%rp1)` 之前，对每个 proc 增加：若 `associated(Rout%ip1(proc)%pi)` 则 `deallocate(Rout%ip1(proc)%pi)`；对 `Rout%rp1(proc)%pr` 同理。这样即使用户未调用 waitsend/waitrecv 就 clean，也不会泄漏。

### 7.6 其他 MCT 模块（简要）

- **m_ConvertMaps.F90 / m_SparseMatrixToMaps.F90 / m_GeneralGrid.F90**：所见 allocate 均在同一子程序或对称路径上有对应 deallocate。
- **m_MCTWorld.F90**：init 中分配的结构在 clean 中 deallocate，对应关系清晰。
- **m_MatAttrVectMul.F90**：临时 AttrVect（xPrimeAV、yPrimeAV、yAVre 等）在出口或错误路径均有 AttrVect_clean。

---

## 8. DA 目录内存泄漏检查与修复

对 **data/DIDA/DA** 下 EnDNN、LETKF、NN、utils 等模块的 allocate/deallocate 与 MCT clean 对应关系做了检查，并修复已发现泄漏。

### 8.1 结论概览

| 模块 | 结论 | 说明 |
|------|------|------|
| **module_da_coupler.F90** | 无泄漏 | MCT 分支中 start_t/length_t/start_n/length_n 等临时数组在同子程序内 deallocate；R_DA2ATM、R_DA2NN、Rearranger、AttrVect、GlobalSegMap 在结束阶段统一 Router_clean/Rearranger_clean/AttrVect_clean/GlobalSegMap_clean；da_data、result_data、recvdata、nn_data 等大数组在周期循环结束后 deallocate，GT 分支 gt_io_send/gt_io_recv 等有 allocated 判断后 deallocate。 |
| **module_nn_coupler.F90** | 无泄漏 | recvdata、gt_io_recv_data、data_in/data_out 等均在清理路径中 if (allocated(...)) deallocate；Router_clean、AttrVect_clean、GlobalSegMap_clean、MCTWorld_clean 成对调用。 |
| **module_da_parallel.F90** | 程序级常驻 | xb、axb、xa、axa 在 num_times==0 时 allocate，供多周期复用，**无对应 deallocate**；若 DA 作为库长期运行且需释放，应在适当时机（如程序退出前）增加 deallocate。当前为“程序生命周期内常驻”，非逐周期泄漏。 |
| **LETKF（letkf_init / letkf_final / read_obs_mod）** | 已修复 | 见 8.2。 |
| **grid_transfer.F90** | 无泄漏 | 各子程序内 allocate 均在正常路径或 cleanup 中有对应 deallocate；早期 return（如 num_peers<=0）前无分配。 |
| **letkf_compute.F90 / letkf_obs.F90** | 无泄漏 | evd_mats、zero_i/zero_j、recv_max/min/avg、request/status 等均在同一子程序出口前 deallocate；obs_ordered%lat/lon 等由 letkf_final 释放。 |

### 8.2 已修复的泄漏（逐文件）

1. **letkf_final.F90**  
   - **obs_lc 及组件**：在 obs_final 循环后对每个 i 增加 `deallocate(obs_lc(i)%obs_data)`、`deallocate(obs_lc(i)%nid)`，最后 `deallocate(obs_lc)`，外包 `if (allocated(obs_lc))`。  
   - **obs_ordered%index_obs / index_lat / index_lon / index_type**：在 letkf_obs 中 allocate，此前未释放；已在 letkf_final 中增加对应 `if (allocated(...)) deallocate(...)`。  
   - **obs_deinit()**：在 letkf_final 末尾调用，释放 read_obs_mod 模块级数组。

2. **read_obs_mod.F90**  
   - **obs_type_list、ov_start、obs_lat_indices**：新增 **obs_deinit()**，在 allocated 时 deallocate，由 letkf_final 调用。  
   - **yo_tmp_3d、src_data**：在 **read_obs_regular** 中当 `ntimes==0` 时 allocate，出口处原先为注释掉的 deallocate；已改为在子程序末尾 `if (allocated(yo_tmp_3d)) deallocate(yo_tmp_3d)`、`if (allocated(src_data)) deallocate(src_data)`。

3. **module_layer.F90**  
   - **my_start、my_length**：在 **layer_init** 中 allocate，**layer_clean** 原先只释放 my_grid、upper_grid；已在 **layer_clean** 中增加 `if (allocated(my_start)) deallocate(my_start)`、`if (allocated(my_length)) deallocate(my_length)`。

4. **module_endnn.F90 / endnn_config**  
   - **layer_x、layer_y、layer_lev、layer_proc、color、dnn_layer_id**：在 **endnn_init** 中 allocate，此前无释放；已在 **module_endnn.F90** 中新增 **endnn_final()**，对上述数组在 allocated 时 deallocate。建议在程序结束或 DA 关闭时调用 **endnn_final()**。

5. **pro_info.F90**  
   - **grid_lat_global、grid_lon_global**：在 init 路径中 allocate，**pro_info_finalize** 原先只释放 grid_lat、grid_lon；已在 **pro_info_finalize** 中增加 `if (allocated(grid_lat_global)) deallocate(grid_lat_global)`、`if (allocated(grid_lon_global)) deallocate(grid_lon_global)`。

### 8.3 按文件与变量逐项核对摘要

| 文件 | 变量/分配点 | 释放点 | 状态 |
|------|-------------|--------|------|
| **module_da_coupler.F90** | start_t/length_t/start_n/length_n、start/length、nn_start/length_n、R_DA2ATM、da_data/result_data/…、recvdata/nn_data/…、gt_* | 同子程序内或结束块内 deallocate；MCT 资源 Router_clean 等 | 无泄漏 |
| **module_nn_coupler.F90** | recvdata、gt_*、data_in/data_out、data_in_slice_fp32/data_out_slice_fp32、perlin_out_1d、temp_data | 清理路径 if (allocated) deallocate；Router_clean/AttrVect_clean 等 | 无泄漏 |
| **module_da_parallel.F90** | xb、axb、xa、axa（num_times==0 时） | 无 | 程序级常驻，见 8.1 |
| **letkf_init.F90** | obs_lc、obs_lc(i)%obs_data、obs_lc(i)%nid | letkf_final（已修复） | 已修复 |
| **letkf_final.F90** | obs_ordered 各成员、obs_ordered%index_* | 本子程序内 deallocate + obs_deinit | 已修复 |
| **read_obs_mod.F90** | obs_type_list、ov_start、obs_lat_indices、yo_tmp_3d、src_data、obsinfo 各成员、obs_latn_tmp 等、randn_1d/randn_3d、temp_err | obs_deinit / read_obs_regular 出口 / obs_final | 已修复 |
| **letkf_obs.F90** | request、status、obs_ordered%lat/lon/index_* | 同子程序 deallocate；index_* 在 letkf_final | 无泄漏 |
| **letkf_compute.F90** | evd_mats、zero_i/zero_j、recv_max/min/avg | 同子程序内 deallocate | 无泄漏 |
| **letkf_core.F90** | iwork、work、hxens、work2、eivec、pa、work1、eival、rrloc | 同子程序内 deallocate | 无泄漏 |
| **grid_transfer.F90** | all_colors、sender_ranks、recv_ranks、peers、comm_descs、send/recv_bufs 等 | 同子程序或 cleanup 内 deallocate | 无泄漏 |
| **da_output.F90** | tmp_3d/tmp_2d、levdeg、bin_data/bin_gather_buf 等；rank0 内部分支 allocate(temp_data) | 同子程序 deallocate；temp_data 由调用方（coupler）在结束阶段释放 | 无泄漏 |
| **module_layer.F90** | my_grid、upper_grid、my_start、my_length | layer_clean（已补 my_start、my_length） | 已修复 |
| **module_endnn.F90** | layer_x、layer_y、layer_lev、layer_proc、color；endnn_config 的 dnn_layer_id | endnn_final()（新增） | 已修复，需调用 endnn_final |
| **perlin_ensemble.F90** | input_field、std_field | 同子程序内 deallocate | 无泄漏 |
| **pro_info.F90** | grid_lat、grid_lon、grid_lat_global、grid_lon_global | pro_info_finalize（已补 grid_lat_global、grid_lon_global） | 已修复 |
| **utils（da_namelist_mod、splitchar、var_info 等）** | 无长期 allocatable 或 开闭文件成对 | — | 无泄漏 |

### 8.4 建议

- **调用 letkf_final**：主程序在 DA 结束或程序退出前应调用 **letkf_final**，以释放 LETKF/观测相关内存并执行 obs_deinit。
- **调用 endnn_final**：若使用 endnn 分支，在程序结束或 DA 关闭时调用 **endnn_final()**，释放 layer_x/layer_y/layer_lev/layer_proc/color/dnn_layer_id。
- **module_da_parallel 的 xb/axb/xa/axa**：若将来需要“单次同化后完全释放”，可在 da_parallel 或上层增加 finalize 路径并 deallocate 这四类数组。

---

