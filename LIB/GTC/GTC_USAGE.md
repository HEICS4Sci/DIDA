# GTC (Grid Transfer C++) 使用指南

GTC 是一个 C++ 实现的 4D 网格数据传输库，提供 Fortran `bind(C)` 接口，用于 DIDA 项目中 DA 与 NN 组件之间的 MPI 跨进程数据交换。它是原有 Fortran `grid_transfer` 模块的替代品，支持 naive、2stage、mstage 三种传输模式。

---

## 目录

1. [CMake 构建集成](#1-cmake-构建集成)
2. [Fortran API 参考](#2-fortran-api-参考)
3. [核心概念](#3-核心概念)
4. [在 DIDA 中替换 GT 为 GTC（comm_middleware == 'gtc'）](#4-在-dida-中替换-gt-为-gtccomm_middleware--gtc)
5. [完整示例代码](#5-完整示例代码)

---

## 1. CMake 构建集成

### 1.1 GTC 库自身的 CMakeLists.txt

GTC 库位于 `LIB/GTC/`，其 CMakeLists.txt 如下：

```cmake
project(gtc LANGUAGES CXX Fortran)

set(gtc_files
  fortran/api_fortran.F90
  src/util.cpp
  src/grid.cpp
  src/trans.cpp
)
add_library(gtc ${gtc_files})
target_compile_options(gtc PRIVATE -O3 -g -Wall -fPIC)
target_include_directories(gtc PUBLIC ./include ./src)
```

GTC 依赖 MPI（通过编译器自动提供）和标准 C++库（stdc++）。

### 1.2 在主项目 CMakeLists.txt 中集成

需要在主项目中做三件事：

**第一步：include Fortran .mod 文件的输出目录**

```cmake
include_directories(build/LIB/GTC)
```

> 这一步确保编译器能找到 `gtc.mod`（由 `api_fortran.F90` 生成）。路径中的 `build/` 是 CMake 构建目录前缀，根据你的构建配置调整。

**第二步：添加子目录**

```cmake
add_subdirectory(LIB/GTC)
```

**第三步：在可执行文件中链接 gtc 和 stdc++**

```cmake
target_link_libraries(your_executable ... gtc stdc++ ...)
```

> `stdc++` 是必须的，因为 GTC 的核心实现是 C++。

### 1.3 最小集成示例

```cmake
cmake_minimum_required(VERSION 3.10)
project(my_project LANGUAGES Fortran CXX)

find_package(MPI REQUIRED)

# 添加 GTC 子目录
add_subdirectory(LIB/GTC)

# 确保能找到 gtc.mod
include_directories(${CMAKE_BINARY_DIR}/LIB/GTC)

# 编译主程序
add_executable(my_app main.F90)
target_link_libraries(my_app gtc stdc++ MPI::MPI_Fortran)
```

---

## 2. Fortran API 参考

使用 `use gtc` 引入模块。所有句柄类型为 `type(c_ptr)`（来自 `iso_c_binding`）。

### 2.1 Grid（网格）

#### `gtc_grid_create`

```fortran
type(c_ptr) function gtc_grid_create(fcomm, my_color, peer_color, &
    xst, xed, yst, yed, zst, zed, wst, wed)
  integer(c_int), value :: fcomm         ! MPI communicator (Fortran 句柄)
  integer(c_int), value :: my_color      ! 本进程的 color 标识
  integer(c_int), value :: peer_color    ! 对端进程的 color 标识
  integer(c_int), value :: xst, xed      ! x 维度范围 [xst, xed]，通常是经度
  integer(c_int), value :: yst, yed      ! y 维度范围 [yst, yed]，通常是纬度
  integer(c_int), value :: zst, zed      ! z 维度范围 [zst, zed]，通常是层数/变量数
  integer(c_int), value :: wst, wed      ! w 维度范围 [wst, wed]，通常是集合成员
end function
```

创建一个 4D 网格描述对象。每个 MPI 进程调用此函数声明自己拥有的 4D 数据块范围。GTC 内部会自动通过 MPI 通信收集所有进程的网格信息，计算出重叠区域。

**参数说明：**

- `fcomm`：所有参与通信的进程共享的 MPI communicator（通常是 `MPI_COMM_WORLD`）
- `my_color` / `peer_color`：用于区分 DA 和 NN 两组进程。例如 DA 进程传 `(DA_Color, NN_Color)`，NN 进程传 `(NN_Color, DA_Color)`
- `xst..wed`：本进程数据在全局网格中的 4D 范围（闭区间，1-based）

#### `gtc_grid_destroy`

```fortran
subroutine gtc_grid_destroy(grid)
  type(c_ptr), value :: grid
end subroutine
```

#### `gtc_grid_num_peers` / `gtc_grid_peer_rank`

```fortran
integer(c_int) function gtc_grid_num_peers(grid)
integer(c_int) function gtc_grid_peer_rank(grid, peer_idx)  ! peer_idx 从 0 开始
```

查询本进程与对端有多少个重叠 peer，以及各 peer 的 MPI rank。

### 2.2 Trans（传输）

#### `gtc_trans_create`

```fortran
type(c_ptr) function gtc_trans_create(grid, mode, sender_color, recv_color)
  type(c_ptr), intent(in) :: grid               ! gtc_grid_create 返回的网格指针
  character(len=*), intent(in) :: mode           ! "naive", "2stage", 或 "mstage"
  integer, intent(in) :: sender_color            ! 发送方的 color
  integer, intent(in) :: recv_color              ! 接收方的 color
end function
```

创建一个传输对象。`sender_color` 和 `recv_color` 指定此次传输的方向（谁发送、谁接收）。

**传输模式：**

- `"naive"`：直接点对点通信，sender 直接发给每个有重叠的 receiver
- `"2stage"`：两阶段传输，通过中间 forwarder 节点聚合后转发，减少通信次数
- `"mstage"`：多跳链式传输，用户指定路由链

#### `gtc_trans_destroy`

```fortran
subroutine gtc_trans_destroy(transfer)
  type(c_ptr), value :: transfer
end subroutine
```

#### `gtc_trans_setup`

```fortran
subroutine gtc_trans_setup(transfer)
  type(c_ptr), value :: transfer
end subroutine
```

完成传输对象的内部初始化。**必须在 `gtc_trans_run` 之前调用**，且必须在所有配置（如 `set_style`、`set_peer_chain`）之后调用。

#### `gtc_trans_2stage_set_style`

```fortran
subroutine gtc_trans_2stage_set_style(transfer, style)
  type(c_ptr), value :: transfer
  integer(c_int), value :: style   ! 1 或 2
end subroutine
```

设置 2stage 模式的 forwarder 选择策略。推荐使用 style=2。**必须在 `gtc_trans_setup` 之前调用。**

#### `gtc_trans_mstage_set_peer_chain`

```fortran
subroutine gtc_trans_mstage_set_peer_chain(transfer, chain)
  integer, intent(in) :: chain(:)   ! [src_rank, hop1, ..., hopN, dst_rank]
end subroutine
```

设置 mstage 模式的多跳路由链。仅由 sender 进程调用，`chain(1)` 必须是调用者自己的 MPI rank。**必须在 `gtc_trans_setup` 之前调用。**

#### `gtc_trans_run`（泛型接口）

```fortran
subroutine gtc_trans_run(transfer, data, layout)
  type(c_ptr), intent(in) :: transfer
  <type> :: data(:,:,:,:)       ! 4D 数组，支持 real(4), real(8), integer(4), integer(8)
  character(len=*), intent(in) :: layout
end subroutine
```

执行数据传输。**sender 和 receiver 都调用同一个函数。**

**参数说明：**

- `transfer`：传输对象指针
- `data`：4D 数组。sender 提供发送数据（不会被修改），receiver 提供接收缓冲区（会被写入数据）
- `layout`：描述 `data` 数组的维度排列顺序，格式为冒号分隔的维名（从最内层到最外层）。维名为 `x`、`y`、`z`、`w`

**layout 示例：**

- `"x:y:z:w"` 表示 `data(nx, ny, nz, nw)`，即 Fortran 默认列主序中第 1 维是 x，第 4 维是 w
- `"w:z:y:x"` 表示 `data(nw, nz, ny, nx)`，维度顺序反过来

> layout 让 GTC 知道你的数组布局方式，从而正确地 pack/unpack 重叠区域的数据。

---

## 3. 核心概念

### 3.1 与旧 grid_transfer 模块的对应关系


| 旧 GT (Fortran)                                                              | GTC (C++)                                                                    | 说明                                     |
| --------------------------------------------------------------------------- | ---------------------------------------------------------------------------- | -------------------------------------- |
| `gt_grid%init(comm, color, peer, xst, xed, yst, yed, mem_st, mem_ed, nlev)` | `gtc_grid_create(comm, color, peer, xst, xed, yst, yed, zst, zed, wst, wed)` | GT 的 nlev 是标量；GTC 的 z 是范围 `[zst, zed]` |
| `gt_transfer%init(grid, GT_MODE_2STAGE, ...)`                               | `gtc_trans_create(grid, "2stage", ...)`                                      | 模式用字符串而非常量                             |
| `gt_transfer%execute(comm, data, tag)`                                      | `gtc_trans_run(transfer, data, layout)`                                      | GTC 不需要 comm 和 tag，但需要 layout          |
| `gt_transfer%cleanup()`                                                     | `gtc_trans_destroy(transfer)`                                                |                                        |
| `gt_grid%cleanup()`                                                         | `gtc_grid_destroy(grid)`                                                     |                                        |


### 3.2 维度映射

旧 GT 的 grid init 签名：`init(comm, my_color, peer_color, xst, xed, yst, yed, mem_st, mem_ed, nlev)`

对应 GTC 的映射为：


| GT 参数            | GTC 参数            | 含义                |
| ---------------- | ----------------- | ----------------- |
| `xst, xed`       | `xst, xed`        | 经度范围              |
| `yst, yed`       | `yst, yed`        | 纬度范围              |
| `nlev`（标量）       | `zst=1, zed=nlev` | 层数/变量数（GTC 用范围表示） |
| `mem_st, mem_ed` | `wst, wed`        | 集合成员范围            |


### 3.3 数据数组布局与 layout 字符串

`layout` 字符串描述了你传入的 4D 数组中各维度的含义（从 Fortran 最内层 dim1 到最外层 dim4）。GTC 根据 layout 自动计算 stride，正确 pack/unpack 重叠区域的数据。

**这意味着你不需要创建中间缓冲区或做 reshape，可以直接把已有数组传给 `gtc_trans_run`，只要 layout 正确描述了数组的维度顺序。**

| 数组声明 | layout | 说明 |
|---|---|---|
| `data(nlon, nlat, nlev, nmem)` | `"x:y:z:w"` | dim1=经度, dim2=纬度, dim3=层, dim4=成员 |
| `data(nmem, nlev, nlat, nlon)` | `"w:z:y:x"` | dim1=成员, dim2=层, dim3=纬度, dim4=经度 |

在 DIDA 中：
- **DA 侧**的 `data_from_svr` / `data_to_svr` 布局为 `(nmem, nlev, nlat, nlon)` → layout `"w:z:y:x"`
- **NN 侧**的 `data_in` / `data_out` 布局为 `(nlon, nlat, nlev, nmem)` → layout `"x:y:z:w"`

两侧可以直接把各自的数据数组传给 `gtc_trans_run`，无需 reshape 或分配额外缓冲区。

### 3.4 生命周期

```
gtc_grid_create       -- 创建网格（每个进程一次）
  ├─ gtc_trans_create  -- 创建传输对象（每个方向一个）
  │   ├─ [gtc_trans_2stage_set_style]  -- 可选：2stage 配置
  │   ├─ [gtc_trans_mstage_set_peer_chain]  -- 可选：mstage 配置
  │   ├─ gtc_trans_setup               -- 必须：完成初始化
  │   ├─ gtc_trans_run                 -- 执行传输（可多次调用）
  │   ├─ gtc_trans_run                 -- ...
  │   └─ gtc_trans_destroy             -- 销毁传输对象
  └─ gtc_grid_destroy                  -- 销毁网格
```

---

## 4. 在 DIDA 中替换 GT 为 GTC（comm_middleware == 'gtc'）

以下说明如何新增 `comm_middleware == 'gtc'` 分支，使 GTC 作为独立的通信后端运行（与现有的 `'mct'` 和 `'gt'` 并列）。

### 4.1 module_da_coupler.F90 修改

#### 4.1.1 模块头部：添加 use 和变量声明

```fortran
module da_coupler
  use gtc
  use iso_c_binding
  ! ... 其他 use 语句 ...

  ! GTC 传输句柄
  type(c_ptr), save :: c_grid_ptr        = c_null_ptr
  type(c_ptr), save :: c_da2nn_ptr       = c_null_ptr   ! DA -> NN 传输
  type(c_ptr), save :: c_nn2da_ptr       = c_null_ptr   ! NN -> DA 传输
```

> 不需要分配额外的数据缓冲区。DA 侧已有的 `data_from_svr` 和 `data_to_svr`（布局 `(nmem, nlev, nlat, nlon)`）可以通过 layout `"w:z:y:x"` 直接传给 GTC。

#### 4.1.2 init_da_coupler：初始化 GTC

在 `init_da_coupler` 子程序中，添加 `'gtc'` 分支：

```fortran
if (trim(comm_middleware) == 'gtc') then
  call log_notice("comm_middleware: DA coupler using GTC (C++)")

  ! 创建网格：x=经度, y=纬度, z=层/变量数, w=集合成员
  c_grid_ptr = gtc_grid_create(MPI_COMM_WORLD, DA_Color, NN_Color, &
                               xst, xed, yst, yed, 1, n_max, 1, svr_ensemble)

  ! 创建 DA->NN 传输 (2stage 模式)
  c_da2nn_ptr = gtc_trans_create(c_grid_ptr, "2stage", DA_Color, NN_Color)
  call gtc_trans_2stage_set_style(c_da2nn_ptr, 2)
  call gtc_trans_setup(c_da2nn_ptr)

  ! 创建 NN->DA 传输 (2stage 模式)
  c_nn2da_ptr = gtc_trans_create(c_grid_ptr, "2stage", NN_Color, DA_Color)
  call gtc_trans_2stage_set_style(c_nn2da_ptr, 2)
  call gtc_trans_setup(c_nn2da_ptr)
end if
```

> **注意**：上面 `gtc_grid_create` 的参数含义：
>
> - `xst, xed` = 本进程的经度范围
> - `yst, yed` = 本进程的纬度范围
> - `1, n_max` = z 维度范围，n_max 是变量/层数总数（对应旧 GT 的 nlev）
> - `1, svr_ensemble` = w 维度范围，DA 侧每个进程持有所有成员

#### 4.1.3 letkf_recv_from_nn：接收数据

```fortran
subroutine letkf_recv_from_nn(gt_tag)
  integer, intent(in) :: gt_tag
  ! ... 'mct' 分支 ...
  ! ... 'gt' 分支 ...
  else if (trim(comm_middleware) == 'gtc') then
    call GPTLstart("letkf_gtc_recv")
    data_from_svr = 0.0
    ! data_from_svr 是 (nmem, nlev, nlat, nlon)，用 layout "w:z:y:x" 直接接收
    call gtc_trans_run(c_nn2da_ptr, data_from_svr, "w:z:y:x")
    call GPTLstop("letkf_gtc_recv")
  end if
end subroutine letkf_recv_from_nn
```

> GTC 根据 layout `"w:z:y:x"` 得知 dim1=成员(w)、dim2=层(z)、dim3=纬度(y)、dim4=经度(x)，自动按正确的 stride 将数据 unpack 到 `data_from_svr` 中。无需中间缓冲区，无需 reshape，无需手动拷贝循环。

#### 4.1.4 letkf_send_to_nn：发送数据

```fortran
subroutine letkf_send_to_nn(gt_tag)
  integer, intent(in) :: gt_tag
  ! ... 'mct' 分支 ...
  ! ... 'gt' 分支 ...
  else if (trim(comm_middleware) == 'gtc') then
    call GPTLstart("letkf_gtc_send")
    ! data_to_svr 是 (nmem, nlev, nlat, nlon)，用 layout "w:z:y:x" 直接发送
    call gtc_trans_run(c_da2nn_ptr, data_to_svr, "w:z:y:x")
    call GPTLstop("letkf_gtc_send")
  end if
end subroutine letkf_send_to_nn
```

#### 4.1.5 clean_da_coupler：清理

```fortran
if (trim(comm_middleware) == 'gtc') then
  call gtc_trans_destroy(c_da2nn_ptr)
  call gtc_trans_destroy(c_nn2da_ptr)
  call gtc_grid_destroy(c_grid_ptr)
end if
```

### 4.2 module_nn_coupler.F90 修改

#### 4.2.1 模块头部

```fortran
module nn_coupler
  use gtc
  use iso_c_binding
  ! ... 其他 use 语句 ...

  ! GTC 传输句柄（NN 侧）
  type(c_ptr), save :: c_grid_ptr        = c_null_ptr
  type(c_ptr), save :: c_da2nn_ptr       = c_null_ptr
  type(c_ptr), save :: c_nn2da_ptr       = c_null_ptr
```

> 同样不需要额外缓冲区。NN 侧已有的 `data_in` 和 `data_out`（布局 `(nlon, nlat, nlev, nmem)`）可以通过 layout `"x:y:z:w"` 直接传给 GTC。
>
> 如果 NN 模块通过 `use da_coupler` 共享了变量名，需注意命名避免冲突（也可以直接用 `da_coupler` 中的同名变量，但确保在不同 MPI 进程中各自初始化）。

#### 4.2.2 init_nn_coupler：初始化 GTC

```fortran
else if (trim(comm_middleware) == 'gtc') then
  call log_notice("comm_middleware: NN coupler using GTC (C++)")

  ! 创建网格：NN 侧 my_color=NN_Color, peer_color=DA_Color
  ! NN 进程通常持有全部经纬度 [1, num_lon] x [1, num_lat]，成员范围 [mem_st, mem_ed]
  c_grid_ptr = gtc_grid_create(MPI_COMM_WORLD, NN_Color, DA_Color, &
                               lon_st, lon_ed, lat_st, lat_ed, 1, dnn_max, mem_st, mem_ed)

  ! DA->NN 传输
  c_da2nn_ptr = gtc_trans_create(c_grid_ptr, "2stage", DA_Color, NN_Color)
  call gtc_trans_2stage_set_style(c_da2nn_ptr, 2)
  call gtc_trans_setup(c_da2nn_ptr)

  ! NN->DA 传输
  c_nn2da_ptr = gtc_trans_create(c_grid_ptr, "2stage", NN_Color, DA_Color)
  call gtc_trans_2stage_set_style(c_nn2da_ptr, 2)
  call gtc_trans_setup(c_nn2da_ptr)

  ! data_in / data_out 在其他地方已分配，这里无需额外分配缓冲区
end if
```

> **DA 与 NN 的 grid 参数对比：**
>
>
> |            | DA 侧                | NN 侧                 |
> | ---------- | ------------------- | -------------------- |
> | my_color   | DA_Color            | NN_Color             |
> | peer_color | NN_Color            | DA_Color             |
> | x (经度)     | xst, xed（分块）        | lon_st, lon_ed（通常全域） |
> | y (纬度)     | yst, yed（分块）        | lat_st, lat_ed（通常全域） |
> | z (层/变量)   | 1, n_max            | 1, dnn_max           |
> | w (成员)     | 1, svr_ensemble（全部） | mem_st, mem_ed（按进程分） |
>

#### 4.2.3 nn_recv_from_letkf：接收数据

```fortran
else if (trim(comm_middleware) == 'gtc') then
  call GPTLstart("nn_gtc_recv")
  data_in = 0.0
  ! data_in 是 (nlon, nlat, nlev, nmem)，用 layout "x:y:z:w" 直接接收
  call gtc_trans_run(c_da2nn_ptr, data_in, "x:y:z:w")
  call GPTLstop("nn_gtc_recv")
end if
```

#### 4.2.4 nn_send_to_letkf：发送数据

```fortran
else if (trim(comm_middleware) == 'gtc') then
  call GPTLstart("nn_gtc_send")
  ! data_out 是 (nlon, nlat, nlev, nmem)，用 layout "x:y:z:w" 直接发送
  call gtc_trans_run(c_nn2da_ptr, data_out, "x:y:z:w")
  call GPTLstop("nn_gtc_send")
end if
```

#### 4.2.5 nn_final：清理

```fortran
else if (trim(comm_middleware) == 'gtc') then
  call gtc_trans_destroy(c_da2nn_ptr)
  call gtc_trans_destroy(c_nn2da_ptr)
  call gtc_grid_destroy(c_grid_ptr)
end if
```

---

## 5. 完整示例代码

以下是一个自包含的 Fortran 程序，演示 GTC 在两组进程（DA 和 NN）之间传输 4D 数据。

重点演示：**DA 和 NN 使用不同的数组布局，通过 layout 字符串让 GTC 自动处理，无需额外缓冲区或 reshape。**

```fortran
program gtc_example
  use iso_c_binding
  use gtc
  use mpi
  implicit none

  integer :: world_rank, world_size, ierr
  integer, parameter :: DA_COLOR = 0
  integer, parameter :: NN_COLOR = 1

  integer :: my_color, peer_color
  type(c_ptr) :: grid_ptr, da2nn_ptr, nn2da_ptr

  ! 网格参数
  integer :: xst, xed, yst, yed, zst, zed, wst, wed
  integer :: nx, ny, nz, nw

  ! DA 侧数据布局: (nmem, nlev, nlat, nlon) 即 "w:z:y:x"
  real(4), allocatable :: da_data(:,:,:,:)
  ! NN 侧数据布局: (nlon, nlat, nlev, nmem) 即 "x:y:z:w"
  real(4), allocatable :: nn_data(:,:,:,:)

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, world_rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)

  ! ============================================================
  ! 假设前半进程为 DA，后半进程为 NN
  ! ============================================================
  if (world_rank < world_size / 2) then
    my_color   = DA_COLOR
    peer_color = NN_COLOR
  else
    my_color   = NN_COLOR
    peer_color = DA_COLOR
  end if

  ! ============================================================
  ! 每个进程声明自己持有的 4D 网格范围
  ! 实际中这些值来自你的 domain decomposition
  ! ============================================================
  if (my_color == DA_COLOR) then
    xst = world_rank * 10 + 1
    xed = (world_rank + 1) * 10
    yst = 1;   yed = 20
    zst = 1;   zed = 5
    wst = 1;   wed = 4         ! DA 侧持有全部 4 个成员
  else
    xst = 1;   xed = 10 * (world_size / 2)
    yst = 1;   yed = 20
    zst = 1;   zed = 5
    wst = world_rank - world_size / 2 + 1
    wed = wst                  ! NN 侧每进程 1 个成员
  end if

  nx = xed - xst + 1
  ny = yed - yst + 1
  nz = zed - zst + 1
  nw = wed - wst + 1

  ! ============================================================
  ! Step 1: 创建网格
  ! ============================================================
  grid_ptr = gtc_grid_create(MPI_COMM_WORLD, my_color, peer_color, &
                             xst, xed, yst, yed, zst, zed, wst, wed)

  ! ============================================================
  ! Step 2: 创建传输对象（DA 和 NN 都要创建）
  ! ============================================================
  da2nn_ptr = gtc_trans_create(grid_ptr, "2stage", DA_COLOR, NN_COLOR)
  call gtc_trans_2stage_set_style(da2nn_ptr, 2)
  call gtc_trans_setup(da2nn_ptr)

  nn2da_ptr = gtc_trans_create(grid_ptr, "2stage", NN_COLOR, DA_COLOR)
  call gtc_trans_2stage_set_style(nn2da_ptr, 2)
  call gtc_trans_setup(nn2da_ptr)

  ! ============================================================
  ! Step 3: 直接使用已有数组执行传输（无需中间缓冲区）
  ! ============================================================
  if (my_color == DA_COLOR) then
    ! DA 的数据布局: (nmem, nlev, nlat, nlon)
    allocate(da_data(nw, nz, ny, nx))
  else
    ! NN 的数据布局: (nlon, nlat, nlev, nmem)
    allocate(nn_data(nx, ny, nz, nw))
  end if

  ! --- Forward: DA -> NN ---
  if (my_color == DA_COLOR) then
    da_data = real(world_rank + 1, 4)
    ! 直接传 da_data，layout 告诉 GTC 它的维度顺序
    call gtc_trans_run(da2nn_ptr, da_data, "w:z:y:x")
  else
    nn_data = 0.0
    ! 直接收到 nn_data 中，layout 不同没关系
    call gtc_trans_run(da2nn_ptr, nn_data, "x:y:z:w")
  end if

  ! --- Reverse: NN -> DA ---
  if (my_color == NN_COLOR) then
    nn_data = nn_data * 2.0
    call gtc_trans_run(nn2da_ptr, nn_data, "x:y:z:w")
  else
    da_data = 0.0
    call gtc_trans_run(nn2da_ptr, da_data, "w:z:y:x")
  end if

  ! ============================================================
  ! Step 4: 清理
  ! ============================================================
  if (allocated(da_data)) deallocate(da_data)
  if (allocated(nn_data)) deallocate(nn_data)
  call gtc_trans_destroy(da2nn_ptr)
  call gtc_trans_destroy(nn2da_ptr)
  call gtc_grid_destroy(grid_ptr)

  call MPI_Finalize(ierr)
end program gtc_example
```

---

## 附录：关键注意事项

1. **layout 让你直接用已有数组，无需缓冲区**：只要 layout 正确描述了数组的维度顺序，GTC 内部会自动计算 stride 来 pack/unpack。sender 和 receiver 甚至可以使用不同的 layout（如 DA 用 `"w:z:y:x"` 而 NN 用 `"x:y:z:w"`），GTC 会自动处理转换。**前提条件**：传入数组的每一维大小必须与 `gtc_grid_create` 时声明的对应维度大小一致，且数组在内存中连续（标准 `allocate` 出来的即可）。如果数组带有 halo 区域（如 `allocate(arr(1-halo:n+halo, ...))`），则不能直接传给 GTC，因为 halo 会导致实际 stride 与 GTC 预期的不同。在 DIDA 中，`data_from_svr`、`data_to_svr`、`data_in`、`data_out` 均无 halo，可以直接使用。
2. **DA 和 NN 所有进程都必须调用 `gtc_grid_create`**：GTC 内部通过 MPI 集合通信收集所有进程的网格信息。DA 进程和 NN 进程使用同一个 communicator（如 `MPI_COMM_WORLD`），但通过 `my_color` / `peer_color` 区分角色。
3. **DA 和 NN 都创建同一组传输对象**：例如 `da2nn` 和 `nn2da` 两个方向的传输，DA 和 NN 进程都需要各自创建。创建时使用相同的 `sender_color` 和 `recv_color`。
4. **`gtc_trans_run` 是阻塞的**：调用返回后，sender 的数据已发送完毕，receiver 的缓冲区已填充完成。
5. **sender 和 receiver 都调用 `gtc_trans_run`**：不需要根据角色调用不同的函数。GTC 内部根据 `sender_color` / `recv_color` 和当前进程的 `my_color` 自动判断是发送还是接收。
6. **数据类型自动分派**：`gtc_trans_run` 是泛型接口，根据传入的 4D 数组类型（`real(4)`, `real(8)`, `integer(4)`, `integer(8)`）自动选择对应的底层 C 函数。
7. **不需要 MPI tag**：与旧 GT 不同，GTC 内部管理 MPI tag，用户无需传入。
8. **`prec_config.inc` 兼容**：GTC 的 Fortran 模块文件 `api_fortran.F90` 引用了 `prec_config.inc`，确保该文件在 include path 中可用。

