#include "tensor.h"
#include "arch_config.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "fengwu_log.h"
#include "memtrack.h"
#include "fengwu_mem.h"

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

int save_tensor_to_file(const Tensor* tensor, const char* filename) {
    FILE* fp = fopen(filename, "wb");
    if (!fp) {
        fengwu_eprintf( "ERROR: Cannot create file %s\n", filename);
        return -1;
    }
    
    size_t element_size = tensor_element_size(tensor->dtype);
    size_t total_elements = tensor->size;
    
    if (fwrite(tensor->data, element_size, total_elements, fp) != total_elements) {
        fengwu_eprintf( "ERROR: Failed to write tensor data to %s\n", filename);
        fclose(fp);
        return -1;
    }
    
    fclose(fp);
    return 0;
}

#if defined(USE_ONEDNN) || defined(ARCH_920F) || defined(ARCH_X86)
// ===================== 920F/X86平台 =====================

Tensor* tensor_create(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node) {
    Tensor* tensor = (Tensor*)fengwu_malloc(sizeof(Tensor));
    if (!tensor) return NULL;
    
    tensor->ndim = ndim;
    tensor->dtype = dtype;
    tensor->numa_node = numa_node;
    tensor->use_hbm = 0;
    tensor->owns_data = 1;
    
    // 分配shape和strides
    tensor->shape = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));
    tensor->strides = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));
    
    // 计算size和strides
    tensor->size = 1;
    for (int32_t i = ndim - 1; i >= 0; i--) {
        tensor->shape[i] = shape[i];
        tensor->strides[i] = tensor->size;
        tensor->size *= shape[i];
    }
    
    // 从内存池分配数据内存（池已按NUMA节点预分配，无需再区分）
    size_t byte_size = tensor->size * tensor_element_size(dtype);
    tensor->data = fengwu_malloc(byte_size);
    
    if (!tensor->data) {
        fengwu_free(tensor->shape);
        fengwu_free(tensor->strides);
        fengwu_free(tensor);
        return NULL;
    }
    
    // memset(tensor->data, 0, byte_size);  
    
    memtrack_alloc(byte_size);
    return tensor;
}

Tensor* tensor_create_view(int64_t* shape, int32_t ndim, DataType dtype, void* data) {
    Tensor* tensor = (Tensor*)fengwu_malloc(sizeof(Tensor));
    if (!tensor || !data) return NULL;
    tensor->data = data;
    tensor->ndim = ndim;
    tensor->dtype = dtype;
    tensor->numa_node = -1;
    tensor->use_hbm = 0;
    tensor->owns_data = 0;
    tensor->shape = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));
    tensor->strides = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));
    if (!tensor->shape || !tensor->strides) {
        if (tensor->shape) fengwu_free(tensor->shape);
        if (tensor->strides) fengwu_free(tensor->strides);
        fengwu_free(tensor);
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

void tensor_destroy(Tensor* tensor) {
    if (!tensor) return;
    if (tensor->owns_data && tensor->data) {
        size_t byte_size = tensor->size * tensor_element_size(tensor->dtype);
        fengwu_free(tensor->data);
        memtrack_free(byte_size);
    }
    fengwu_free(tensor->shape);
    fengwu_free(tensor->strides);
    fengwu_free(tensor);
}

#elif defined(USE_SWDNN)
// ===================== SW平台：移除NUMA支持，强制64字节对齐 =====================

Tensor* tensor_create(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node) {
    Tensor* tensor = (Tensor*)fengwu_malloc(sizeof(Tensor));
    if (!tensor) return NULL;
    
    tensor->ndim = ndim;
    tensor->dtype = dtype;
    tensor->numa_node = numa_node;
    tensor->use_hbm = 0;
    tensor->owns_data = 1;
    
    // 分配shape和strides
    tensor->shape = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));
    tensor->strides = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));
    
    // 计算size和strides
    tensor->size = 1;
    for (int32_t i = ndim - 1; i >= 0; i--) {
        tensor->shape[i] = shape[i];
        tensor->strides[i] = tensor->size;
        tensor->size *= shape[i];
    }
    
    // 从内存池分配数据内存（池已按64字节对齐）
    size_t byte_size = tensor->size * tensor_element_size(dtype);
    size_t alloc_size = (byte_size + 63) & ~(size_t)63;
    
    tensor->data = fengwu_malloc(alloc_size);
    
    if (!tensor->data) {
        fengwu_eprintf( "ERROR: Failed to allocate memory for tensor from pool: size=%zu (alloc=%zu)\n",
                byte_size, alloc_size);
        fengwu_free(tensor->shape);
        fengwu_free(tensor->strides);
        fengwu_free(tensor);
        return NULL;
    }
    
    // 初始化数据为0
    memset(tensor->data, 0, alloc_size);
    
    memtrack_alloc(alloc_size);
    return tensor;
}

Tensor* tensor_create_view(int64_t* shape, int32_t ndim, DataType dtype, void* data) {
    Tensor* tensor = (Tensor*)fengwu_malloc(sizeof(Tensor));
    if (!tensor || !data) return NULL;
    tensor->data = data;
    tensor->ndim = ndim;
    tensor->dtype = dtype;
    tensor->numa_node = -1;
    tensor->use_hbm = 0;
    tensor->owns_data = 0;
    tensor->shape = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));
    tensor->strides = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));
    if (!tensor->shape || !tensor->strides) {
        if (tensor->shape) fengwu_free(tensor->shape);
        if (tensor->strides) fengwu_free(tensor->strides);
        fengwu_free(tensor);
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

void tensor_destroy(Tensor* tensor) {
    if (!tensor) return;
    if (tensor->owns_data && tensor->data) {
        size_t byte_size = tensor->size * tensor_element_size(tensor->dtype);
        /* SW 平台分配时补齐到 64B，追踪也用补齐后的大小 */
        size_t alloc_size = (byte_size + 63) & ~(size_t)63;
        fengwu_free(tensor->data);
        memtrack_free(alloc_size);
    }
    fengwu_free(tensor->shape);
    fengwu_free(tensor->strides);
    fengwu_free(tensor);
}

#else
#error "No tensor implementation selected. Please define USE_ONEDNN, USE_SWDNN, ARCH_920F, or ARCH_X86"
#endif
