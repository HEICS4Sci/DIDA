# FengWu inference library (DIDA NN)

FengWu 推理 C 库，供 DIDA `module_nn_coupler` 通过 `fengwu_fortran.f90` 的 iso_c_binding 调用。

## 来源

关键代码从 `data/fengwu_inference` 同步至本目录，仅保留库所需部分（无 main、无 Fortran 可执行文件）。

## 平台

- **x86 / kp**：使用 oneDNN，需安装 oneDNN（默认 `/usr/local`，可用 `-DDNNL_ROOT=...` 指定）。
- **sw**：使用 `c_model-sw` 的 swdnn/swblas，依赖 `DA/NN/c_model-sw/include` 与 `DA/NN/c_model-sw/libs`，并启用 Athread 从核。

## 构建

由 `DA/utils` 的 CMake 在配置时通过 `add_subdirectory(../NN/fengwu)` 引入，无需单独配置。  
根目录构建示例：

```bash
cd /path/to/DIDA
mkdir build && cd build
cmake .. -DDIDA_PLATFORM=x86   # 或 kp / sw
make
```

## 依赖

- **x86/kp**：OpenMP、oneDNN (libdnnl.so)、可选 NUMA。
- **sw**：swdnn、swblas2、Athread（从核 athread_slave.o）。

## 更新上游

从 `data/fengwu_inference` 更新到本目录时，可覆盖：

- `include/`
- `src/core/`（含 athread 相关）
- `src/operators/`
- `src/model/`
- `src/fengwu_api.c`

注意：`fengwu_api.c` 中 SW 的 include 已改为 `"swdnn.h"` / `"layers.h"`（由 CMake 添加 `c_model-sw/include`）。
