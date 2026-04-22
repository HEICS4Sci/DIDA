# DIDA 整数计算全路径静态分析报告

## 覆盖范围
- 入口: `DRIVE/dida_drive.F90` (`program dida`)
- 静态扫描文件数: **300**
- 可达子程序/程序数: **125**
- 可达源文件数: **34**
- 条件编译分支: 已按源码 `#if/#ifdef/#ifndef` 收集并写入“条件编译上下文”列

## 统计
- 整数相关表达式总数: **3057**
- 可计算上界: **215**
- 不可确定上界: **2842**
- 超过 int32 条目: **2**
- 全量表格: `/home/thdida_group/zhouyx/data/DIDA/anal/dida_integer_exprs_full_table.csv`

## 已确认的 int32 风险（人工校核）
| 文件 | 行号 | 代码表达式 | 最大整数值 | 是否超过 int32 | 备注 |
|---|---:|---|---:|---|---|
| `DA/LETKF/src/letkf_compute.F90` | 328 | `人工校核: int(collect_lat_num, 8) * int(collect_lon_num, 8) * int(ens, 8) * int(ens, 8) * int(yb_size, 8)` | 7564500000 | 是 | 按 max_collect_latlon=3, collect_lat_num=collect_lon_num=3, ens=10250, yb_size=8 |
| `DA/LETKF/src/letkf_compute.F90` | 727 | `人工校核: int(collect_lat_num, 8) * int(collect_lon_num, 8) * int(ens, 8) * int(ens, 8) * int(yb_size, 8)` | 7564500000 | 是 | 按 max_collect_latlon=3, collect_lat_num=collect_lon_num=3, ens=10250, yb_size=8 |

## 不可确定上界的主要原因
- 依赖运行时输入/namelist/MPI消息内容（如 `nobsl`、局地观测计数、通信计数）。
- 依赖跨过程数据流（本子程序内未出现足够赋值约束）。
- 同名过程多定义或外部库过程，静态解析存在语义歧义。

## 调用覆盖附录
- `ATM/utils/namelist_mod.F90`
- `COUPLER/src/dida_timing_mod.F90`
- `COUPLER/src/module_coupler.F90`
- `COUPLER/src/module_coupler_config.F90`
- `COUPLER/src/module_coupler_log.F90`
- `DA/EnDNN/src/da_namelist_mod.F90`
- `DA/EnDNN/src/letkf_utils.F90`
- `DA/EnDNN/src/module_da_coupler.F90`
- `DA/EnDNN/src/module_da_parallel.F90`
- `DA/LETKF/src/letkf.F90`
- `DA/LETKF/src/letkf_compute.F90`
- `DA/LETKF/src/letkf_core.F90`
- `DA/LETKF/src/letkf_init.F90`
- `DA/LETKF/src/letkf_obs copy.F90`
- `DA/LETKF/src/letkf_obs.F90`
- `DA/LETKF/src/letkf_workspace.F90`
- `DA/LETKF/src/letkf_yb.F90`
- `DA/LETKF/src/obs_make.F90`
- `DA/LETKF/src/read_obs_mod.F90`
- `DA/NN/src/module_nn_coupler.F90`
- `DA/perlin/perlin_c_interface.F90`
- `DA/perlin/perlin_ensemble.F90`
- `DA/utils/da_namelist_mod.F90`
- `DA/utils/da_output.F90`
- `DA/utils/my_mempool_mod.F90`
- `DA/utils/pro_info.F90`
- `DA/utils/splitchar.F90`
- `DA/utils/vert_coord_mod.F90`
- `DRIVE/dida_drive.F90`
- `LIB/GTC/fortran/api_fortran.F90`
- `LIB/MCT/mpeu/m_mpif90.F90`
- `LIB/REDIS/src/redis_mod.F90`
- `LIB/container/src/hash_table_mod.F90`
- `LIB/fiona/src/fiona_mod.F90`

### 未解析定义的调用名（节选）
- `apply_truncation`
- `attrvect_clean`
- `attrvect_exportrattr`
- `attrvect_importrattr`
- `attrvect_init`
- `attrvect_zero`
- `c_f_pointer`
- `dataset`
- `datasets`
- `date_and_time`
- `dgemm`
- `dsyevd`
- `execute_command_line`
- `fiona_output`
- `get_command_argument`
- `get_dsytrd_2stage_lwork`
- `get_environment_variable`
- `globalsegmap_clean`
- `globalsegmap_init`
- `gptlfinalize`
- `gptlinitialize`
- `gptlpr_summary_file`
- `gptlstart`
- `gptlstop`
- `gt_da2nn_2stage`
- `gt_da2nn_naive`
- `gt_grid`
- `gt_grid_io`
- `gt_io_da2nn`
- `gt_nn2da_2stage`
- `gt_nn2da_naive`
- `gtc_trans_mstage_set_style`
- `gtc_trans_run`
- `iter`
- `mct_recv`
- `mct_send`
- `mctworld_clean`
- `mctworld_init`
- `mpi_allgather`
- `mpi_allreduce`
- `mpi_barrier`
- `mpi_bcast`
- `mpi_cart_get`
- `mpi_comm_create_group`
- `mpi_comm_group`
- `mpi_comm_split`
- `mpi_gather`
- `mpi_gatherv`
- `mpi_group_range_incl`
- `mpi_irecv`
- `mpi_isend`
- `mpi_recv`
- `mpi_send`
- `mpi_waitall`
- `rearranger_init`
- `rearranger_rearrange`
- `router_clean`
- `router_init`
- `router_init_py`
- `rsl_error_dup1`

## 结果表预览（前80行）
| 文件 | 行号 | 代码表达式 | 最大整数值 | 是否超过 int32 | 备注 |
|---|---:|---|---:|---|---|
| `ATM/utils/namelist_mod.F90` | 299 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 330 | `赋值RHS: vector_num = (member_total + member_num - 1) / member_num` | 不可确定 | 不可确定 | 不可确定: 缺少上界变量 member_num,member_total |
| `ATM/utils/namelist_mod.F90` | 330 | `下标/参数表达式: member_total + member_num - 1` | 不可确定 | 不可确定 | 不可确定: 缺少上界变量 member_num,member_total |
| `ATM/utils/namelist_mod.F90` | 336 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 337 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 338 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 339 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 340 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 341 | `下标/参数表达式: num_proc_total /= 0` | 不可确定 | 不可确定 | 不可确定: 缺少上界变量 num_proc_total |
| `ATM/utils/namelist_mod.F90` | 342 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 344 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 345 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 346 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 347 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 348 | `下标/参数表达式: coarse_pole_mul /= 0` | 不可确定 | 不可确定 | 不可确定: 缺少上界变量 coarse_pole_mul |
| `ATM/utils/namelist_mod.F90` | 349 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 350 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 352 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 353 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 354 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 355 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 356 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 357 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 358 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 359 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 360 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 361 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 362 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 363 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 364 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 365 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 366 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 367 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 368 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 369 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 370 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 371 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 372 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 373 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 374 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 375 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 376 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 377 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 378 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 379 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 380 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 382 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 384 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 386 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 388 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 389 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 391 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 392 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 394 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 395 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 396 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 398 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 400 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 402 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 403 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 404 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 405 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 408 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 409 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 410 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 412 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 414 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 416 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 417 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 419 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 420 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 421 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 422 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 423 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 424 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 425 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 427 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 429 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 431 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
| `ATM/utils/namelist_mod.F90` | 433 | `下标/参数表达式: *` | 不可确定 | 不可确定 | 不可确定: 语法/函数 invalid syntax (<string>, line 1) |
