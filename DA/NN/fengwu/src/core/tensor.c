#include "tensor.h"
#include "memory.h"
#include "arch_config.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

// ===================== 架构无关的实现 =====================
size_t tensor_element_size(DataType dtype) {
    switch (dtype) {
        case DTYPE_FP32: return 4;
        case DTYPE_FP16: return 2;
        case DTYPE_BF16: return 2;
        case DTYPE_INT8: return 1;
        case DTYPE_INT32: return 4;
        case DTYPE_INT64: return 8;
        default: return 0;
    }
}

int64_t tensor_get_size(const Tensor* tensor) {
    int64_t size = 1;
    for (int32_t i = 0; i < tensor->ndim; i++) {
        size *= tensor->shape[i];
    }
    return size;
}

void tensor_copy(Tensor* dst, const Tensor* src) {
    if (!dst || !src) return;
    if (dst->size != src->size || dst->dtype != src->dtype) return;
    
    size_t byte_size = src->size * tensor_element_size(src->dtype);
    memcpy(dst->data, src->data, byte_size);
}

int tensor_load_from_file(Tensor* tensor, const char* filename) {
    FILE* fp = fopen(filename, "rb");
    if (!fp) return -1;
    
    size_t byte_size = tensor->size * tensor_element_size(tensor->dtype);
    size_t read_size = fread(tensor->data, 1, byte_size, fp);
    fclose(fp);
    
    return (read_size == byte_size) ? 0 : -1;
}

int tensor_save_to_file(const Tensor* tensor, const char* filename) {
    FILE* fp = fopen(filename, "wb");
    if (!fp) return -1;
    
    size_t byte_size = tensor->size * tensor_element_size(tensor->dtype);
    size_t write_size = fwrite(tensor->data, 1, byte_size, fp);
    fclose(fp);
    
    return (write_size == byte_size) ? 0 : -1;
}

void tensor_normalize(Tensor* tensor, const float* mean, const float* std) {
    if (tensor->dtype != DTYPE_FP32) return;

    if (!mean || !std) return;  

    float* data = (float*)tensor->data;
    // 假设tensor shape是 [B, C, H, W]
    int64_t batch = tensor->shape[0];
    int64_t channels = tensor->shape[1];
    int64_t height = tensor->shape[2];
    int64_t width = tensor->shape[3];
    int64_t spatial_size = height * width;
    
    #pragma omp parallel for collapse(2)
    for (int64_t b = 0; b < batch; b++) {
        for (int64_t c = 0; c < channels; c++) {
            int64_t offset = (b * channels + c) * spatial_size;
            for (int64_t i = 0; i < spatial_size; i++) {
                data[offset + i] = (data[offset + i] - mean[c]) / std[c];
            }
        }
    }
}

void tensor_denormalize(Tensor* tensor, const float* mean, const float* std) {
    if (tensor->dtype != DTYPE_FP32) return;
    
    float* data = (float*)tensor->data;
    int64_t size = tensor->size;
    
    #pragma omp parallel for
    for (int64_t i = 0; i < size; i++) {
        int64_t channel = i % tensor->shape[0];
        data[i] = data[i] * std[channel] + mean[channel];
    }
}

void tensor_print_info(const Tensor* tensor) {
    printf("Tensor Info:\n");
    printf("  Shape: [");
    for (int32_t i = 0; i < tensor->ndim; i++) {
        printf("%ld%s", tensor->shape[i], (i < tensor->ndim - 1) ? ", " : "");
    }
    printf("]\n");
    printf("  Size: %ld\n", tensor->size);
    printf("  Dtype: %d\n", tensor->dtype);
    printf("  NUMA: %d\n", tensor->numa_node);
    printf("  HBM: %d\n", tensor->use_hbm);
}

Tensor* tensor_create_hbm(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node) {
    Tensor* tensor = tensor_create(shape, ndim, dtype, numa_node);
    if (tensor) {
        tensor->use_hbm = 1;
        // TODO: 实际分配HBM内存的逻辑
    }
    return tensor;
}

#if defined(USE_ONEDNN)
// ===================== 920F平台：使用NUMA =====================
#include <numa.h>

Tensor* tensor_create(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node) {
    Tensor* tensor = (Tensor*)malloc(sizeof(Tensor));
    if (!tensor) return NULL;
    
    tensor->ndim = ndim;
    tensor->dtype = dtype;
    tensor->numa_node = numa_node;
    tensor->use_hbm = 0;
    tensor->owns_data = 1;
    
    // 分配shape和strides
    tensor->shape = (int64_t*)malloc(ndim * sizeof(int64_t));
    tensor->strides = (int64_t*)malloc(ndim * sizeof(int64_t));
    
    // 计算size和strides
    tensor->size = 1;
    for (int32_t i = ndim - 1; i >= 0; i--) {
        tensor->shape[i] = shape[i];
        tensor->strides[i] = tensor->size;
        tensor->size *= shape[i];
    }
    
    // 分配数据内存 (NUMA感知)
    size_t byte_size = tensor->size * tensor_element_size(dtype);
    if (numa_node >= 0) {
        tensor->data = numa_alloc_onnode(byte_size, numa_node);
    } else {
        tensor->data = malloc(byte_size);
    }
    
    if (!tensor->data) {
        free(tensor->shape);
        free(tensor->strides);
        free(tensor);
        return NULL;
    }
    
    // memset(tensor->data, 0, byte_size);  
    
    return tensor;
}

Tensor* tensor_create_view(int64_t* shape, int32_t ndim, DataType dtype, void* data) {
    Tensor* tensor = (Tensor*)malloc(sizeof(Tensor));
    if (!tensor || !data) return NULL;
    tensor->data = data;
    tensor->ndim = ndim;
    tensor->dtype = dtype;
    tensor->numa_node = -1;
    tensor->use_hbm = 0;
    tensor->owns_data = 0;
    tensor->shape = (int64_t*)malloc(ndim * sizeof(int64_t));
    tensor->strides = (int64_t*)malloc(ndim * sizeof(int64_t));
    if (!tensor->shape || !tensor->strides) {
        if (tensor->shape) free(tensor->shape);
        if (tensor->strides) free(tensor->strides);
        free(tensor);
        return NULL;
    }
    tensor->size = 1;
    for (int32_t i = ndim - 1; i >= 0; i--) {
        tensor->shape[i] = shape[i];
        tensor->strides[i] = tensor->size;
        tensor->size *= shape[i];
    }
    return tensor;
}

// 新增：需要零初始化的版本（用于特殊情况）
Tensor* tensor_create_zeros(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node) {
    Tensor* tensor = tensor_create(shape, ndim, dtype, numa_node);
    if (tensor) {
        size_t byte_size = tensor->size * tensor_element_size(dtype);
        memset(tensor->data, 0, byte_size);
    }
    return tensor;
}

void tensor_destroy(Tensor* tensor) {
    if (!tensor) return;
    if (tensor->owns_data && tensor->data) {
        if (tensor->numa_node >= 0) {
            numa_free(tensor->data, tensor->size * tensor_element_size(tensor->dtype));
        } else {
            free(tensor->data);
        }
    }
    free(tensor->shape);
    free(tensor->strides);
    free(tensor);
}

#elif defined(USE_SWDNN)
// ===================== SW平台：移除NUMA支持，强制64字节对齐 =====================

Tensor* tensor_create(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node) {
    Tensor* tensor = (Tensor*)malloc(sizeof(Tensor));
    if (!tensor) return NULL;
    
    tensor->ndim = ndim;
    tensor->dtype = dtype;
    tensor->numa_node = numa_node;
    tensor->use_hbm = 0;
    tensor->owns_data = 1;
    
    // 分配shape和strides
    tensor->shape = (int64_t*)malloc(ndim * sizeof(int64_t));
    tensor->strides = (int64_t*)malloc(ndim * sizeof(int64_t));
    
    // 计算size和strides
    tensor->size = 1;
    for (int32_t i = ndim - 1; i >= 0; i--) {
        tensor->shape[i] = shape[i];
        tensor->strides[i] = tensor->size;
        tensor->size *= shape[i];
    }
    
    // 分配数据内存（申威平台要求64字节对齐以支持从核访问）
    size_t byte_size = tensor->size * tensor_element_size(dtype);
    // 某些从核 DMA / 向量化内核对传输长度也有对齐要求，保险起见把分配大小也补齐到 64B
    size_t alloc_size = (byte_size + 63) & ~(size_t)63;
    
    // 使用64字节对齐分配，满足申威从核LDM访问要求
    void* aligned_data = NULL;
    int ret = posix_memalign(&aligned_data, 64, alloc_size);
    
    if (ret != 0 || aligned_data == NULL) {
        fprintf(stderr, "ERROR: Failed to allocate 64-byte aligned memory for tensor: size=%zu (alloc=%zu)\n",
                byte_size, alloc_size);
        free(tensor->shape);
        free(tensor->strides);
        free(tensor);
        return NULL;
    }
    
    tensor->data = aligned_data;
    
    // 初始化数据为0
    memset(tensor->data, 0, alloc_size);
    
    return tensor;
}

Tensor* tensor_create_view(int64_t* shape, int32_t ndim, DataType dtype, void* data) {
    Tensor* tensor = (Tensor*)malloc(sizeof(Tensor));
    if (!tensor || !data) return NULL;
    tensor->data = data;
    tensor->ndim = ndim;
    tensor->dtype = dtype;
    tensor->numa_node = -1;
    tensor->use_hbm = 0;
    tensor->owns_data = 0;
    tensor->shape = (int64_t*)malloc(ndim * sizeof(int64_t));
    tensor->strides = (int64_t*)malloc(ndim * sizeof(int64_t));
    if (!tensor->shape || !tensor->strides) {
        if (tensor->shape) free(tensor->shape);
        if (tensor->strides) free(tensor->strides);
        free(tensor);
        return NULL;
    }
    tensor->size = 1;
    for (int32_t i = ndim - 1; i >= 0; i--) {
        tensor->shape[i] = shape[i];
        tensor->strides[i] = tensor->size;
        tensor->size *= shape[i];
    }
    return tensor;
}

// 新增：需要零初始化的版本（用于特殊情况）
// SW平台的tensor_create已经默认零初始化，所以这里直接调用tensor_create即可
Tensor* tensor_create_zeros(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node) {
    // SW平台的tensor_create已经默认零初始化，所以直接返回即可
    return tensor_create(shape, ndim, dtype, numa_node);
}

void tensor_destroy(Tensor* tensor) {
    if (!tensor) return;
    if (tensor->owns_data && tensor->data) {
        free(tensor->data);
    }
    free(tensor->shape);
    free(tensor->strides);
    free(tensor);
}

#else
#error "No tensor implementation selected. Please define USE_ONEDNN or USE_SWDNN"
#endif
