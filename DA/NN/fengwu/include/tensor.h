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
Tensor* tensor_create_zeros(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node);  // 零初始化版本
Tensor* tensor_create_hbm(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node);
/** 创建视图：使用外部 data，tensor_destroy 时不释放 data */
Tensor* tensor_create_view(int64_t* shape, int32_t ndim, DataType dtype, void* data);
void tensor_destroy(Tensor* tensor);

// 张量操作
Tensor* tensor_reshape(Tensor* tensor, int64_t* new_shape, int32_t new_ndim);
Tensor* tensor_transpose(Tensor* tensor, int32_t* perm);
Tensor* tensor_slice(Tensor* tensor, int64_t* start, int64_t* end);
void tensor_copy(Tensor* dst, const Tensor* src);

// 数据加载和保存
int tensor_load_from_file(Tensor* tensor, const char* filename);
int tensor_save_to_file(const Tensor* tensor, const char* filename);

// 归一化操作
void tensor_normalize(Tensor* tensor, const float* mean, const float* std);
void tensor_denormalize(Tensor* tensor, const float* mean, const float* std);

// 工具函数
size_t tensor_element_size(DataType dtype);
int64_t tensor_get_size(const Tensor* tensor);
void tensor_print_info(const Tensor* tensor);

#endif // FENGWU_TENSOR_H
