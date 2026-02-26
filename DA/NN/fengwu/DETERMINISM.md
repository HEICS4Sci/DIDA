# FengWu 推理确定性说明（相同输入 → 相同二进制输出）

相同输入下推理结果二进制不一致的可能原因与修复建议如下。

---

## 1. OpenMP 中对同一输出位置的浮点累加（`#pragma omp atomic`）

**位置**：`src/model/model.c`

- **约 2389–2417 行**：`conv_transpose2d_forward` 中按 `(b, ic)` 并行，内层对 `output[out_idx] += ...` 使用 `#pragma omp atomic`。
- **约 3577–3610 行**：decoder 分支中另一处 ConvTranspose2d 实现，同样对 `out_data[out_idx] += ...` 使用 `#pragma omp atomic`。

**原因**：浮点加法不满足结合律，多个线程对同一 `out_idx` 的累加顺序随调度变化，导致最后一位浮点差异，二进制不同。

**修复建议**：改为**按输出位置并行**，每个 `(b, oc, oh, ow)` 由单线程顺序累加，不再使用 atomic。

- 外层并行：`#pragma omp parallel for collapse(4)` 遍历 `(b, oc, oh, ow)`。
- 内层对每个输出点顺序遍历所有贡献的 `(ic, ih, iw, kh, kw)`，用局部变量 `sum` 累加后一次写 `output[...] = sum`。
- 关系：`oh = ih*stride_h + kh - pad_h`，`ow = iw*stride_w + kw - pad_w`，可反解 `kh = oh + pad_h - ih*stride_h`，`kw = ow + pad_w - iw*stride_w`，只对合法的 `(ih, iw, kh, kw)` 累加。

---

## 2. oneDNN 默认非确定性算法

**位置**：`src/operators/matmul.c`、`src/operators/conv.c`（以及可能的 deconv/activation/layernorm）

创建 primitive descriptor 时最后一个参数为 `NULL`（无属性），oneDNN 可能选用含原子或非确定性实现的算法，导致运行间结果不完全一致。

**修复建议**：在创建 matmul/conv/deconv 等 primitive descriptor 前：

1. `dnnl_primitive_attr_create(&attr)`
2. `dnnl_primitive_attr_set_deterministic(attr, 1)`
3. 将 `attr` 传入对应的 `dnnl_*_primitive_desc_create(..., attr)`
4. `dnnl_primitive_attr_destroy(attr)`

例如 matmul 中把 `dnnl_matmul_primitive_desc_create(..., NULL)` 的最后一个 `NULL` 改为上述 `attr`；conv 中把 `dnnl_convolution_forward_primitive_desc_create(..., NULL)` 的最后一个参数改为 `conv_attr`。deconv、layernorm、activation 等若使用 oneDNN 且需可复现，同样可加上 deterministic 属性。

---

## 3. 其他检查项

- **Dropout**：`src/operators/activation.c` 中 `op_dropout` 在推理时已直接返回，不引入随机性。
- **OpenMP**：其余 `#pragma omp parallel for schedule(static)` 且无共享写/无 reduction 的循环，一般不会引入非确定性。
- **环境**：固定 `OMP_NUM_THREADS`、运行环境与 oneDNN 版本，有利于复现。

按上述修改后，相同输入应得到相同的推理二进制结果（在相同硬件与库版本下）。
