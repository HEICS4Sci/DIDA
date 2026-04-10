#include "tensor.h"
#include "arch_config.h"
#include "timing.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "fengwu_log.h"
#include "memtrack.h"
#include "fengwu_mem.h"

// ===================== FP16 类型定义 =====================
// 优先使用 _Float16（C23标准，clang/gcc 均支持向量化）
// __fp16 在 arm_sve.h 中被 emulate 为 float，不会触发真正的 SIMD 向量化
// 参考：https://discourse.llvm.org/t/how-to-auto-vectorize-fp16-loop-under-arm-sve/78036
#if defined(__FLT16_MAX__)
    // _Float16：C23标准，clang/gcc 均可真正向量化（FCVTN/FCVTL 指令）
    typedef _Float16 fp16_t;
    #define FP16_NATIVE_SUPPORT 1
#elif defined(__ARM_FP16_FORMAT_IEEE) || defined(__aarch64__)
    // 回退到 __fp16（部分编译器版本不支持 _Float16）
    typedef __fp16 fp16_t;
    #define FP16_NATIVE_SUPPORT 1
#else
    // 无原生支持，使用软件转换
    typedef uint16_t fp16_t;
    #define FP16_NATIVE_SUPPORT 0
#endif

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

#if defined(USE_ONEDNN)
// ===================== 920F平台：使用NUMA =====================
#include <numa.h>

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
    
    // 从内存池分配数据内存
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

Tensor* tensor_create_hbm(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node) {
#if defined(ARCH_X86)
    /* X86平台无HBM，直接走DDR */
    return tensor_create(shape, ndim, dtype, numa_node);
#else
    Tensor* tensor = (Tensor*)fengwu_malloc(sizeof(Tensor));
    if (!tensor) return NULL;

    tensor->ndim = ndim;
    tensor->dtype = dtype;
    tensor->numa_node = numa_node;
    tensor->use_hbm = 1;
    tensor->owns_data = 1;

    tensor->shape = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));
    tensor->strides = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));

    tensor->size = 1;
    for (int32_t i = ndim - 1; i >= 0; i--) {
        tensor->shape[i] = shape[i];
        tensor->strides[i] = tensor->size;
        tensor->size *= shape[i];
    }

    size_t byte_size = tensor->size * tensor_element_size(dtype);
    tensor->data = fengwu_malloc_hbm(byte_size);  /* HBM池，失败自动fallback DDR */

    if (!tensor->data) {
        fengwu_free(tensor->shape);
        fengwu_free(tensor->strides);
        fengwu_free(tensor);
        return NULL;
    }

    memtrack_alloc(byte_size);
    return tensor;
#endif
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

/* SW平台无HBM支持，tensor_create_hbm 直接等同于 tensor_create */
Tensor* tensor_create_hbm(int64_t* shape, int32_t ndim, DataType dtype, int32_t numa_node) {
    return tensor_create(shape, ndim, dtype, numa_node);
}

#else
#error "No tensor implementation selected. Please define USE_ONEDNN or USE_SWDNN"
#endif


// ===================== FP32 ↔ FP16 转换实现 =====================

#if !FP16_NATIVE_SUPPORT
// 软件实现的 FP32 → FP16 转换（IEEE 754 半精度，round-to-nearest-even）
static inline uint16_t fp32_to_fp16_soft(float f) {
    union { float f; uint32_t u; } v;
    v.f = f;
    uint32_t x = v.u;
    
    uint32_t sign = (x >> 16) & 0x8000;
    int32_t  exp  = ((x >> 23) & 0xFF) - 127 + 15;
    uint32_t frac = (x >> 13) & 0x3FF;
    
    if (exp <= 0) {
        return (uint16_t)sign;
    } else if (exp >= 31) {
        return (uint16_t)(sign | 0x7C00);
    }
    
    // round-to-nearest-even：检查 guard bit（第12位）和 sticky bits（低12位）
    uint32_t guard  = (x >> 12) & 1;
    uint32_t sticky = x & 0xFFF;
    // 若 guard=1 且 (sticky!=0 或 frac 末位为1)，则进位
    frac += guard & (sticky ? 1u : (frac & 1u));
    // 进位可能导致 frac 溢出到指数位
    if (frac > 0x3FF) {
        frac = 0;
        exp++;
        if (exp >= 31) return (uint16_t)(sign | 0x7C00);  // 溢出 → Inf
    }
    return (uint16_t)(sign | ((uint32_t)exp << 10) | frac);
}

// 软件实现的 FP16 → FP32 转换
static inline float fp16_to_fp32_soft(uint16_t h) {
    uint32_t sign = (h & 0x8000) << 16;
    int32_t exp = (h >> 10) & 0x1F;
    uint32_t frac = h & 0x3FF;
    
    if (exp == 0) {
        // 零或非规格化数
        if (frac == 0) {
            union { uint32_t u; float f; } v;
            v.u = sign;
            return v.f;
        }
        // 非规格化数转换
        exp = 1;
        while (!(frac & 0x400)) {
            frac <<= 1;
            exp--;
        }
        frac &= 0x3FF;
    } else if (exp == 31) {
        // Inf 或 NaN
        union { uint32_t u; float f; } v;
        v.u = sign | 0x7F800000 | (frac << 13);
        return v.f;
    }
    
    union { uint32_t u; float f; } v;
    v.u = sign | ((exp - 15 + 127) << 23) | (frac << 13);
    return v.f;
}
#endif

void convert_fp32_to_fp16(void* __restrict dst, const float* __restrict src, size_t n) {
    if (!dst || !src || n == 0) return;
    TIMING_FUNC_START();
    
    fp16_t* __restrict dst_fp16 = (fp16_t*)dst;
    
#if FP16_NATIVE_SUPPORT
    // _Float16 路径：编译器可生成 FCVTN/FCVTL 向量指令（SVE/NEON）
    // #pragma omp simd 提示编译器做 SIMD 向量化，无线程启动开销
    // 大数组（>65536）才启用多线程，避免线程开销抵消收益
    #pragma omp parallel for schedule(static) if(n > 65536)
    for (size_t i = 0; i < n; i++) {
        dst_fp16[i] = (fp16_t)src[i];
    }
#else
    // 软件转换（无原生 FP16 支持的平台）
    #pragma omp parallel for schedule(static) if(n > 65536)
    for (size_t i = 0; i < n; i++) {
        dst_fp16[i] = fp32_to_fp16_soft(src[i]);
    }
#endif
    TIMING_FUNC_END();
}

void convert_fp16_to_fp32(float* __restrict dst, const void* __restrict src, size_t n) {
    if (!dst || !src || n == 0) return;
    TIMING_FUNC_START();
    
    const fp16_t* __restrict src_fp16 = (const fp16_t*)src;
    
#if FP16_NATIVE_SUPPORT
    // _Float16 路径：编译器可生成 FCVTL 向量指令
    #pragma omp parallel for schedule(static) if(n > 65536)
    for (size_t i = 0; i < n; i++) {
        dst[i] = (float)src_fp16[i];
    }
#else
    // 软件转换
    #pragma omp parallel for schedule(static) if(n > 65536)
    for (size_t i = 0; i < n; i++) {
        dst[i] = fp16_to_fp32_soft(src_fp16[i]);
    }
#endif
    TIMING_FUNC_END();
}

void* alloc_and_convert_fp32_to_fp16(const float* src, size_t n, int use_hbm) {
    if (!src || n == 0) return NULL;
    
    // 分配 FP16 缓冲区（64字节对齐以优化 SIMD）
    size_t byte_size = n * sizeof(fp16_t);
    size_t alloc_size = (byte_size + 63) & ~(size_t)63;
    
    void* dst = use_hbm ? fengwu_malloc_hbm(alloc_size) : fengwu_malloc(alloc_size);
    if (!dst) {
        fengwu_eprintf("ERROR: Failed to allocate FP16 buffer: size=%zu\n", alloc_size);
        return NULL;
    }
    
    convert_fp32_to_fp16(dst, src, n);
    return dst;
}

void free_fp16_buffer(void* ptr) {
    if (ptr) {
        fengwu_free(ptr);
    }
}

// ===================== FP16 激活值 Tensor 辅助函数 =====================

Tensor* tensor_create_fp16_from_fp32(const Tensor* fp32_tensor, int use_hbm) {
    if (!fp32_tensor || !fp32_tensor->data) return NULL;

    Tensor* fp16 = (Tensor*)fengwu_malloc(sizeof(Tensor));
    if (!fp16) return NULL;

    fp16->ndim  = fp32_tensor->ndim;
    fp16->dtype = DTYPE_FP16;
    fp16->size  = fp32_tensor->size;
    fp16->numa_node = fp32_tensor->numa_node;
    fp16->use_hbm   = use_hbm;
    fp16->owns_data = 1;

    fp16->shape   = (int64_t*)fengwu_malloc(fp16->ndim * sizeof(int64_t));
    fp16->strides = (int64_t*)fengwu_malloc(fp16->ndim * sizeof(int64_t));
    if (!fp16->shape || !fp16->strides) {
        if (fp16->shape)   fengwu_free(fp16->shape);
        if (fp16->strides) fengwu_free(fp16->strides);
        fengwu_free(fp16);
        return NULL;
    }
    for (int32_t i = 0; i < fp16->ndim; i++) {
        fp16->shape[i]   = fp32_tensor->shape[i];
        fp16->strides[i] = fp32_tensor->strides ? fp32_tensor->strides[i] : 0;
    }

    size_t byte_size = fp16->size * sizeof(fp16_t);
    fp16->data = use_hbm ? fengwu_malloc_hbm(byte_size) : fengwu_malloc(byte_size);
    if (!fp16->data) {
        fengwu_free(fp16->shape);
        fengwu_free(fp16->strides);
        fengwu_free(fp16);
        return NULL;
    }

    convert_fp32_to_fp16(fp16->data, (const float*)fp32_tensor->data, fp16->size);
    memtrack_alloc(byte_size);
    return fp16;
}

Tensor* tensor_expand_fp16_to_fp32(const Tensor* fp16_tensor, int use_hbm) {
    if (!fp16_tensor || !fp16_tensor->data) return NULL;

    Tensor* fp32 = (Tensor*)fengwu_malloc(sizeof(Tensor));
    if (!fp32) return NULL;

    fp32->ndim  = fp16_tensor->ndim;
    fp32->dtype = DTYPE_FP32;
    fp32->size  = fp16_tensor->size;
    fp32->numa_node = fp16_tensor->numa_node;
    fp32->use_hbm   = use_hbm;
    fp32->owns_data = 1;

    fp32->shape   = (int64_t*)fengwu_malloc(fp32->ndim * sizeof(int64_t));
    fp32->strides = (int64_t*)fengwu_malloc(fp32->ndim * sizeof(int64_t));
    if (!fp32->shape || !fp32->strides) {
        if (fp32->shape)   fengwu_free(fp32->shape);
        if (fp32->strides) fengwu_free(fp32->strides);
        fengwu_free(fp32);
        return NULL;
    }
    for (int32_t i = 0; i < fp32->ndim; i++) {
        fp32->shape[i]   = fp16_tensor->shape[i];
        fp32->strides[i] = fp16_tensor->strides ? fp16_tensor->strides[i] : 0;
    }

    size_t byte_size = fp32->size * sizeof(float);
    fp32->data = use_hbm ? fengwu_malloc_hbm(byte_size) : fengwu_malloc(byte_size);
    if (!fp32->data) {
        fengwu_free(fp32->shape);
        fengwu_free(fp32->strides);
        fengwu_free(fp32);
        return NULL;
    }

    convert_fp16_to_fp32((float*)fp32->data, fp16_tensor->data, fp32->size);
    memtrack_alloc(byte_size);
    return fp32;
}

void tensor_compress_fp32_to_fp16(Tensor* fp16_dst, const Tensor* fp32_src) {
    if (!fp16_dst || !fp32_src) return;
    if (fp16_dst->size != fp32_src->size) return;
    convert_fp32_to_fp16(fp16_dst->data, (const float*)fp32_src->data, fp16_dst->size);
}
