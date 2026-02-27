# 设计方案：初值集合在 NN 侧生成/读取并一次性发给 LETKF

## 1. 目标

将 `module_da_coupler.F90` 中 634–761 行的初值逻辑迁移到 **NN 侧**（C 或 Python）：

- **在线**：NN 侧在线生成集合（如调用 Perlin）
- **离线**：NN 侧从文件读取集合
- 生成/读取后，NN 使用 **MCT 或 GT** 按 LETKF–NN 原有交互模式，**一次性**把初值发给 LETKF，同化流程其余部分不变。

需同时支持 **C 版本** 与 **Python 版本** 的 NN，且 Python 需能调用 `data/DIDA/DA/perlin`；namelist 中的 `online_perlin_enabled`、`init_root_path` 等以 **命令行参数** 形式传给 NN 端（参考 `run.sh` / `submit/`）。

---

## 2. 当前流程简述

### 2.1 Fortran 侧（EnDNN，634–761）

- **在线 Perlin**：`generate_members_main(...)` → 得到 `perlin_data(num_lon*num_lat*dnn_max)`（当前实现里按 `nc_mem=1` 写进 `nc_data`）。
- **离线**：从 `init_root_path` 下按成员 ID 读 `.bin`，填 `nc_data(num_lon, num_lat, dnn_max, nc_mem)`。
- **发给 LETKF**：
  - **MCT**：`recv_ncdata` → `AttrVect_importRAttr(NC_AV,"val",...)` → `Rearranger_rearrange(NC_AV, DA_AV_NN, R_NC2DA)` → `AttrVect_exportRAttr(DA_AV_NN,"val", nn_data)` → `data_from_svr`。
  - **GT**：填 `gt_io_send(num_lon, num_lat, dnn_max, nc_mem)` → `gt_io_da2nn%execute(..., 9001)`（DA 发 NN），再 `gt_nn2da_2stage%execute(..., gt_io_recv, 9002)`（DA 收）；NN 侧先 `gt_io_da2nn%execute(..., 9001)` 收，再 `gt_nn2da_2stage%execute(..., 9002)` 发回，DA 用 `gt_io_recv` 填 `data_from_svr`。

### 2.2 NN 侧当前行为（GT）

- `module_nn_coupler.F90`：先 `gt_io_recv_data = 0`，`gt_io_da2nn%execute(..., 9001)` **收** DA 发来的初值，再 `gt_nn2da_2stage%execute(..., gt_io_recv_data, 9002)` **发**回 DA（相当于把 DA 给的初值按 DA 分解布局发回去）。

---

## 3. 目标流程（初值在 NN 侧）

### 3.1 约定

- 新增逻辑开关：**初值由 NN 侧负责**（由 namelist/CLI 控制，如与 `online_perlin_enabled` 或独立 `init_from_nn` 一致即可）。
- NN 侧（C 或 Python）：
  - **在线**：在 NN 进程/秩上生成集合（如调用 Perlin C 接口或 Python 封装）。
  - **离线**：在 NN 侧按成员读 `.bin`（路径由 `init_root_path` 等给出）。
- 数据布局：NN 侧持有与现有 **NN 分解一致** 的缓冲区（如 GT 下 `(local_nlon, local_nlat, dnn_max, local_nmem)`），按 **原有 LETKF–NN 交互** 发一次给 LETKF。

### 3.2 GT 路径

- **DA（EnDNN）**：
  - 若初值在 NN 侧：**不再**做 Perlin/离线读，**不再**调用 `gt_io_da2nn%execute(..., 9001)` 发送初值。
  - 仅保留：`gt_nn2da_2stage%execute(MPI_COMM_WORLD, gt_io_recv, 9002)` 收初值，再填 `data_from_svr`。
- **NN**：
  - 若初值在 NN 侧：生成或读入后，填好与 `gt_io_recv_data` 同形状的发送缓冲，**直接** `gt_nn2da_2stage%execute(MPI_COMM_WORLD, send_buf, 9002)` 发一次；**不再**在初值阶段收 9001。

即：初值阶段只保留 **NN → DA 的 9002 一次发送**，沿用现有 `gt_nn2da_2stage` 与网格描述。

### 3.3 MCT 路径

- **DA**：若初值在 NN 侧，不再填 `NC_AV`、不做 `R_NC2DA`；改为一次 **MCT_Recv**（接收 NN 发来的初值）写入与 `DA_AV_NN` 兼容的缓冲区，再 `AttrVect_exportRAttr` 填 `data_from_svr`（与现有 cycle 中 NN→DA 的 Recv 一致即可）。
- **NN**：生成或读入后，把数据填入现有发送用 AttrVect（与 cycle 中发给 DA 的布局一致），做一次 **MCT_Send**。

即：初值阶段使用与正常 cycle 相同的 NN→DA 的 MCT 发送/接收，只做一次。

---

## 4. 命令行参数（与 run.sh / submit 对齐）

- 由 `run.sh` 从 namelist 解析并传给 NN 进程（Python 或 C 入口）：
  - `online_perlin_enabled`：是否在线生成（Perlin）；建议传为 `--online_perlin_enabled`（true/false 或 1/0）。
  - `init_root_path`：离线时初值文件路径（如 `.../member_test` 或 `.../exp25_0.bin`）；建议 `--init_root_path`。
- 已有参数继续保留：`--total_num`、`--bias_rank`、`--num_cycles`、`--num_lon`、`--num_lat` 等（见 `run.sh` 与 `submit/kp.sh`、`x86.sh`）。
- 实现要点：
  - 在 `run.sh` 中增加对 `online_perlin_enabled`、`init_root_path` 的 grep/解析，并 `export`。
  - 在 `submit/*.sh` 中，当 `ai_use_python == true` 时，在启动 Python 的命令行中追加 `--online_perlin_enabled $online_perlin_enabled`、`--init_root_path "$init_root_path"`（若需兼容空格路径，注意引号）。

---

## 5. Python 调用 Perlin 的封装

### 5.1 Perlin 现状

- **C 接口**：`LIB/perlin/src/perlin_sphere.c` 中 `generate_members_(input_field, std_field, output_bundles, num_members, num_lev, num_lon, num_lat, octaves, persistence, amplitude, stretch, task_id)`；数组为 C 连续 float。
- **Fortran**：`DA/perlin/perlin_ensemble.F90` 中 `generate_members_main` 在 LETKF 通信子上按秩读文件、扩展 `perlin_std_profile` 为 3D、再调 C 的 `generate_members`（每秩生成 1 个成员）。

### 5.2 封装方式建议

- **方案 A（推荐）**：**ctypes / cffi 调用 libperlin**
  - 将 Perlin 编译为共享库（如 `libperlin.so`），在 Python 中 `cdll.LoadLibrary`（或 cffi）加载 `generate_members_`。
  - Python 侧：准备 `input_field`（单成员初值，可从单文件读或常量）、`std_field`（由 namelist 的 `perlin_std_profile` 扩展为 3D，或读自配置文件），按 NN 的 `local_nmem` 或全局成员数分批调用 `generate_members_`（如每秩生成 `local_nmem` 个成员，`task_id=rank`），得到 `output_bundles` 再按 NN 布局填发送缓冲。
  - 优点：无额外进程、无中间文件，与现有 C 实现一致。
- **方案 B**：**子进程调用独立可执行文件**
  - 编写小型 C/Fortran 程序：读命令行参数（如 `--num_members`、`--task_id`、`--init_file`、`--std_profile` 等），调用 `generate_members_`，将结果写二进制到 stdout 或文件。
  - Python 用 `subprocess` 调用该可执行文件，读入二进制结果再填发送缓冲。
  - 优点：接口简单、与现有构建解耦；缺点：多进程与 I/O 开销。

建议优先实现 **方案 A**；若构建或部署上暂时无法提供 `libperlin.so`，可先用方案 B 作为过渡。

### 5.3 Python 侧需要从 namelist/CLI 得到的量

- `online_perlin_enabled`、`init_root_path`（见上）。
- Perlin 参数：`octaves`、`persistence`、`amplitude`、`stretch`；若暂不通过 namelist 传，可先写死或从配置文件读，后续再改为 CLI。
- 网格与成员：`num_lon`、`num_lat`、`dnn_max`（或等效 lev 数）、成员数/每秩成员数（已有 `--total_num`、`--num_lon`、`--num_lat` 等）。

---

## 6. C / Fortran NN 侧（非 Python）

- 当 NN 为 C/Fortran（如 `dida.exe` 中 NN 秩、`module_nn_coupler`）且初值在 NN 侧时：
  - 每个 NN 秩根据 `online_perlin_enabled` / `init_root_path`：
    - **在线**：调用现有 Perlin C 接口（需将 perlin 链入 NN 可执行或通过共享库）；若沿用 `generate_members_main`，需注意其当前基于 LETKF comm，可考虑新增“NN 通信子版”的生成例程，或在一秩上生成再广播（视性能与实现复杂度取舍）。
    - **离线**：按本秩负责的成员 ID 读 `.bin`，填本地发送缓冲。
  - 填好后用现有 **GT**：`gt_nn2da_2stage%execute(..., send_buf, 9002)`；**MCT**：填 AttrVect 后 `MCT_Send` 一次。

---

## 7. Fortran LETKF + Fortran NN 已实现（NN 侧在线生成）

- **Namelist**：`init_from_nn = .true.` 表示初值由 NN 侧提供；配合 `online_perlin_enabled = .true.` 表示 NN 侧在线 Perlin 生成。须使用 `comm_middleware = 'gt'`，且 Fortran NN 须为独立进程（`ai_share_process = .false.`），这样 drive 会执行 NN 的 `nn_init` / `nn_run`。
- **DA 侧**：当 `init_from_nn` 时不再做 Perlin/离线读、不发送 9001，仅执行 `gt_nn2da_2stage%execute(..., 9002)` 接收初值并填入 `data_from_svr`。
- **NN 侧**：在 `nn_init` 中通过命令行参数 1 读取 namelist（含 `namelist_perlin`）；在 `nn_run` 初值阶段若 `init_from_nn .and. online_perlin_enabled`，则调用 `generate_members_nn_rank`（见 `perlin_ensemble.F90`）在本秩生成 `local_nmem` 个成员，填入 `gt_io_recv_data` 后执行 `gt_nn2da_2stage%execute(..., 9002)` 发送给 LETKF。
- **Perlin**：`generate_members_nn_rank` 每秩读种子文件（与 DA 一致的路径规则，成员 0）、扩展 `perlin_std_profile`、调用 C 的 `generate_members_`，输出按 (lon,lat,lev,member) 填入 GT 发送缓冲。

---

## 8. 实现步骤建议（其余）

1. **Namelist / CLI**  
   - 在 `run.sh` 中解析 `online_perlin_enabled`、`init_root_path` 并 export。  
   - 在 `submit/kp.sh`、`submit/x86.sh` 中给 Python 追加 `--online_perlin_enabled`、`--init_root_path`。

2. **DA 侧（EnDNN）**  
   - 增加“初值由 NN 侧提供”的分支（可由 `online_perlin_enabled` 或新变量 `init_from_nn` 控制）：  
     - GT：不填 `gt_io_send`、不执行 9001 发送；只执行 9002 接收并填 `data_from_svr`。  
     - MCT：不填 `NC_AV`、不做 `R_NC2DA`；改为一次 MCT_Recv 填 `DA_AV_NN` 再导出到 `data_from_svr`。

3. **NN 侧（Python）**  
   - 解析 `--online_perlin_enabled`、`--init_root_path`。  
   - 初值阶段：若在线，则调用 Python 封装的 Perlin（方案 A 或 B）；若离线，则按成员读 `.bin`。  
   - 将结果填成与现有 MCT/GT 发送一致的布局，做 **一次** MCT_Send 或 GT 9002 发送。

4. **NN 侧（C/Fortran）**  
   - 在 `module_nn_coupler`（或等价入口）中，根据配置在初值阶段做“生成或读入 → 填缓冲 → 9002/MCT 发一次”。

5. **Perlin Python 封装**  
   - 实现 `data/DIDA/DA/perlin` 的 Python 可调用接口（方案 A：libperlin + ctypes；或方案 B：可执行文件 + subprocess），并保证数组布局、类型与 C 接口一致。

---

## 9. 参考文件

- 初值逻辑：`data/DIDA/DA/EnDNN/src/module_da_coupler.F90` 634–761。  
- Namelist：`data/DIDA/test/namelists/m16.input`（如 6–7 行 `online_perlin_enabled`、`init_root_path`）。  
- 运行与提交：`data/DIDA/test/run.sh`、`data/DIDA/test/submit/kp.sh`、`data/DIDA/test/submit/x86.sh`。  
- Perlin C：`data/DIDA/LIB/perlin/src/perlin_sphere.c`；Fortran：`data/DIDA/DA/perlin/perlin_ensemble.F90`、`perlin_c_interface.F90`。  
- NN 初值收/发：`data/DIDA/DA/NN/src/module_nn_coupler.F90`（如 196–200 行 9001/9002）。
