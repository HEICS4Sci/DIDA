#ifndef FENGWU_TENSOR_H
#define FENGWU_TENSOR_H

#include <stdint.h>
#include <stddef.h>

// 数据类型枚举
typedef enum {
    DTYPE_FP32,
    DTYPE_FP16,
    DTYPE_BF16,
    DTYPE_INT8,
    DTYPE_INT32,
    DTYPE_INT64
} DataType;

// 张量结构体
typedef struct {
    void* data;              // 数据指针
    int64_t* shape;          // 形状数组
    int64_t* strides;        // 步长数组
    int32_t ndim;            // 维度数
    DataType dtype;          // 数据类型
    size_t size;             // 总元素数
    int32_t numa_node;       // NUMA节点ID (-1表示未绑定)
    int32_t use_hbm;         // 是否使用HBM内存
    int32_t owns_data;       // 1=张量拥有data并负责释放，0=视图不释放data
} Tensor;

// 张量创建和销毁
Tensor* tensor_create(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node);
/** 创建视图：使用外部 data，tensor_destroy 时不释放 data */
Tensor* tensor_create_view(int64_t* shape, int32_t ndim, DataType dtype, void* data);
/** 创建HBM tensor：data从HBM池分配，HBM不可用时自动fallback到DDR */
Tensor* tensor_create_hbm(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node);
void tensor_destroy(Tensor* tensor);

// 张量操作
void tensor_copy(Tensor* dst, const Tensor* src);

// 数据加载和保存
int tensor_load_from_file(Tensor* tensor, const char* filename);
int save_tensor_to_file(const Tensor* tensor, const char* filename);

// 工具函数
size_t tensor_element_size(DataType dtype);

// ===================== FP32 ↔ FP16 转换函数 =====================
// 用于混合精度计算（如 cblas_shgemm）

/**
 * 将 FP32 数组转换为 FP16
 * @param dst   目标 FP16 数组（需预分配）
 * @param src   源 FP32 数组
 * @param n     元素数量
 * @note 使用 OpenMP 并行加速大数组转换
 */
void convert_fp32_to_fp16(void* __restrict dst, const float* __restrict src, size_t n);

/**
 * 将 FP16 数组转换为 FP32
 * @param dst   目标 FP32 数组（需预分配）
 * @param src   源 FP16 数组
 * @param n     元素数量
 * @note 使用 OpenMP 并行加速大数组转换
 */
void convert_fp16_to_fp32(float* __restrict dst, const void* __restrict src, size_t n);

/**
 * 分配 FP16 缓冲区并将 FP32 数据转换进去
 * @param src     源 FP32 数组
 * @param n       元素数量
 * @param use_hbm 1=使用HBM内存，0=使用DDR内存
 * @return        新分配的 FP16 数组，失败返回 NULL，调用者负责释放
 */
void* alloc_and_convert_fp32_to_fp16(const float* src, size_t n, int use_hbm);

/**
 * 释放 FP16 缓冲区
 * @param ptr   由 alloc_and_convert_fp32_to_fp16 分配的指针
 */
void free_fp16_buffer(void* ptr);

// ===================== FP16 激活值 Tensor 辅助函数 =====================
// 用于 USE_FP16_GEMM 模式下的激活值 FP16 存储优化

/**
 * 创建 FP16 激活 tensor 并将 FP32 数据转换写入
 * @param fp32_tensor  源 FP32 tensor
 * @param use_hbm      1=从HBM池分配，0=从DDR池分配
 * @return             新分配的 DTYPE_FP16 tensor，失败返回 NULL
 */
Tensor* tensor_create_fp16_from_fp32(const Tensor* fp32_tensor, int use_hbm);

/**
 * 将 FP16 tensor 解压为 FP32 tensor（新分配）
 * @param fp16_tensor  源 DTYPE_FP16 tensor
 * @param use_hbm      1=从HBM池分配，0=从DDR池分配
 * @return             新分配的 DTYPE_FP32 tensor，失败返回 NULL
 */
Tensor* tensor_expand_fp16_to_fp32(const Tensor* fp16_tensor, int use_hbm);

/**
 * 将 FP32 tensor 的数据原地压缩写入已分配的 FP16 tensor
 * @param fp16_dst  目标 DTYPE_FP16 tensor（已分配，shape/size 需与 fp32_src 一致）
 * @param fp32_src  源 DTYPE_FP32 tensor
 */
void tensor_compress_fp32_to_fp16(Tensor* fp16_dst, const Tensor* fp32_src);

#endif // FENGWU_TENSOR_H