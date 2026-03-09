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
| module_da_coupler.F90 | gt_send_data                | (local_nlon, local_nlat, dnn_max, ens) yb_type  | local_nlon×local_nlat×dnn_max×ens×B          | DA→NN 发送     |
| module_da_coupler.F90 | gt_recv_data_reverse_2stage | 同上                                              | 同上                                           | NN→DA 两阶段收   |
| module_da_coupler.F90 | gt_io_send                  | (num_lon, num_lat, dnn_max, nc_mem) 或 (1,1,1,1) | nc_mem>0 时 num_grids_coupler×nc_mem×B，否则 1×B | 初值/NC 阶段发 NN |
| module_da_coupler.F90 | gt_io_recv                  | (local_nlon, local_nlat, dnn_max, ens) yb_type  | local_nlon×local_nlat×dnn_max×ens×B          | 初值/NC 阶段收 NN |


**本类合计：**

- **MCT**：`M_通信(MCT) = (avsize + av_nsize + nn_size + nc_size)×B`
- **GT**：`M_通信(GT) = 2×local_nlon×local_nlat×dnn_max×ens×B + [nc_mem>0: num_grids_coupler×nc_mem×B + local_nlon×local_nlat×dnn_max×ens×B；否则 1×B]`

```
M_通信_MCT =  (avsize + av_nsize + nn_size + nc_size)×B
M_通信_GT  = 2ensxlocal_gridsxB + num_gridsxB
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
M_初始化           = 5xnum_gridsxB
M_局部格点         ≈ 6(ens+1)xlocal_gridsxB
M_观测             ≈ ensxOxBxda_nmax + ((ens+5)B+12)M
M_LETKF计算        ≈ 6ens²×B + 2ensxMxB
M_输出             = local_gridsxB ( + num_grids x B [bin输出] )
M_通信_GT          = 2ensxlocal_gridsxB + num_gridsxB
```

**总内存估计：**

```
M_overall
= 5num_gridsxB ( + num_gridsxB [GT IO]) + ( + num_grids x B [bin输出] )
+ (8ens+7)xlocal_gridsxB
+ 6ens²×B
+ (3ensB + 5B + 12) M
+ ensxOxBxda_nmax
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

