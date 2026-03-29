#include "operators.h"
#include "timing.h"
#include "arch_config.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include "fengwu_log.h"

#if defined(USE_ONEDNN)
// ===================== 920F平台：oneDNN实现 =====================
#include <dnnl.h>
#include <omp.h>

// 全局oneDNN引擎和流（单例模式）
static dnnl_engine_t g_act_engine = NULL;
static dnnl_stream_t g_act_stream = NULL;
static int g_act_onednn_initialized = 0;

// 初始化oneDNN引擎和流
static int init_act_onednn() {
    if (g_act_onednn_initialized) {
        return 0;
    }
    
    dnnl_status_t status = dnnl_engine_create(&g_act_engine, dnnl_cpu, 0);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create oneDNN engine for activation: %d\n", status);
        return -1;
    }
    
    status = dnnl_stream_create(&g_act_stream, g_act_engine, dnnl_stream_default_flags);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create oneDNN stream for activation: %d\n", status);
        dnnl_engine_destroy(g_act_engine);
        g_act_engine = NULL;
        return -1;
    }
    
    g_act_onednn_initialized = 1;
    return 0;
}

// 清理oneDNN资源（forward declaration for cache cleanup）
static void softmax_cache_cleanup(void);
static void gelu_cache_cleanup(void);

void cleanup_act_onednn() {
    softmax_cache_cleanup();
    gelu_cache_cleanup();
    if (g_act_stream != NULL) {
        dnnl_stream_destroy(g_act_stream);
        g_act_stream = NULL;
    }
    if (g_act_engine != NULL) {
        dnnl_engine_destroy(g_act_engine);
        g_act_engine = NULL;
    }
    g_act_onednn_initialized = 0;
}

/* 主线程预热 */
void op_onednn_warmup_activation(void) {
    (void)init_act_onednn();
}

// ==================== GELU Primitive 缓存 ====================
#define GELU_CACHE_SIZE 16

typedef struct {
    int valid;
    int ndims;
    int64_t dims[DNNL_MAX_NDIMS];
    dnnl_primitive_t prim;
    dnnl_primitive_desc_t pd;
    dnnl_memory_desc_t src_md;
    dnnl_memory_desc_t dst_md;
    const_dnnl_memory_desc_t q_src_md;
    const_dnnl_memory_desc_t q_dst_md;
} GeluCacheEntry;

static GeluCacheEntry g_gelu_cache[GELU_CACHE_SIZE];
static int g_gelu_cache_initialized = 0;

static void gelu_cache_init(void) {
    if (g_gelu_cache_initialized) return;
    memset(g_gelu_cache, 0, sizeof(g_gelu_cache));
    g_gelu_cache_initialized = 1;
}

static void gelu_cache_cleanup(void) {
    for (int i = 0; i < GELU_CACHE_SIZE; i++) {
        GeluCacheEntry* e = &g_gelu_cache[i];
        if (e->valid) {
            if (e->prim) dnnl_primitive_destroy(e->prim);
            if (e->pd)   dnnl_primitive_desc_destroy(e->pd);
            if (e->dst_md) dnnl_memory_desc_destroy(e->dst_md);
            if (e->src_md) dnnl_memory_desc_destroy(e->src_md);
            e->valid = 0;
        }
    }
    g_gelu_cache_initialized = 0;
}

static GeluCacheEntry* gelu_cache_get(int ndims, const dnnl_dims_t dims) {
    gelu_cache_init();
    for (int i = 0; i < GELU_CACHE_SIZE; i++) {
        GeluCacheEntry* e = &g_gelu_cache[i];
        if (!e->valid || e->ndims != ndims) continue;
        int match = 1;
        for (int d = 0; d < ndims; d++) {
            if (e->dims[d] != dims[d]) { match = 0; break; }
        }
        if (match) return e;
    }
    /* 未命中，找空槽 */
    int slot = -1;
    for (int i = 0; i < GELU_CACHE_SIZE; i++) {
        if (!g_gelu_cache[i].valid) { slot = i; break; }
    }
    if (slot < 0) {
        GeluCacheEntry* e = &g_gelu_cache[0];
        if (e->prim) dnnl_primitive_destroy(e->prim);
        if (e->pd)   dnnl_primitive_desc_destroy(e->pd);
        if (e->dst_md) dnnl_memory_desc_destroy(e->dst_md);
        if (e->src_md) dnnl_memory_desc_destroy(e->src_md);
        e->valid = 0;
        slot = 0;
    }
    GeluCacheEntry* e = &g_gelu_cache[slot];
    memset(e, 0, sizeof(*e));

    dnnl_format_tag_t format_tag;
    if      (ndims == 4) format_tag = dnnl_nchw;
    else if (ndims == 3) format_tag = dnnl_abc;
    else if (ndims == 2) format_tag = dnnl_ab;
    else                 format_tag = dnnl_a;

    dnnl_status_t status;
    status = dnnl_memory_desc_create_with_tag(&e->src_md, ndims, dims, dnnl_f32, format_tag);
    if (status != dnnl_success) return NULL;
    status = dnnl_memory_desc_create_with_tag(&e->dst_md, ndims, dims, dnnl_f32, format_tag);
    if (status != dnnl_success) { dnnl_memory_desc_destroy(e->src_md); e->src_md = NULL; return NULL; }

    status = dnnl_eltwise_forward_primitive_desc_create(
        &e->pd, g_act_engine, dnnl_forward_inference,
        dnnl_eltwise_gelu_erf, e->src_md, e->dst_md, 0.0f, 0.0f, NULL);
    if (status != dnnl_success) {
        dnnl_memory_desc_destroy(e->dst_md); e->dst_md = NULL;
        dnnl_memory_desc_destroy(e->src_md); e->src_md = NULL;
        return NULL;
    }
    status = dnnl_primitive_create(&e->prim, e->pd);
    if (status != dnnl_success) {
        dnnl_primitive_desc_destroy(e->pd); e->pd = NULL;
        dnnl_memory_desc_destroy(e->dst_md); e->dst_md = NULL;
        dnnl_memory_desc_destroy(e->src_md); e->src_md = NULL;
        return NULL;
    }
    dnnl_primitive_desc_query(e->pd, dnnl_query_src_md, 0, &e->q_src_md);
    dnnl_primitive_desc_query(e->pd, dnnl_query_dst_md, 0, &e->q_dst_md);

    e->ndims = ndims;
    for (int d = 0; d < ndims; d++) e->dims[d] = dims[d];
    e->valid = 1;
    return e;
}

// GELU激活函数实现 (使用oneDNN 3.4.0优化，带 primitive 缓存)
void op_gelu(const Tensor* input, Tensor* output, OpContext* ctx) {
    TIMING_FUNC_START();
    if (!input || !output || !input->data || !output->data) {
        fengwu_eprintf( "ERROR: NULL pointer in op_gelu!\n");
        TIMING_FUNC_END();
        return;
    }
    
    if (init_act_onednn() != 0) {
        fengwu_eprintf( "ERROR: Failed to initialize oneDNN for activation\n");
        goto fallback;
    }
    
    {
        int ndims = input->ndim;
        dnnl_dims_t dims;
        for (int32_t i = 0; i < ndims; i++) dims[i] = input->shape[i];

        GeluCacheEntry* ce = gelu_cache_get(ndims, dims);
        if (!ce) {
            fengwu_eprintf( "WARNING: GELU cache miss & create failed, fallback\n");
            goto fallback;
        }

        dnnl_memory_t src_mem = NULL, dst_mem = NULL;
        dnnl_memory_create(&src_mem, ce->q_src_md, g_act_engine, (void*)input->data);
        dnnl_memory_create(&dst_mem, ce->q_dst_md, g_act_engine, (void*)output->data);

        dnnl_exec_arg_t args[] = {
            {DNNL_ARG_SRC, src_mem},
            {DNNL_ARG_DST, dst_mem},
        };
        dnnl_status_t status = dnnl_primitive_execute(ce->prim, g_act_stream, 2, args);
        dnnl_stream_wait(g_act_stream);

        dnnl_memory_destroy(dst_mem);
        dnnl_memory_destroy(src_mem);

        if (status != dnnl_success) {
            fengwu_eprintf( "ERROR: GELU execute failed: %d\n", status);
            goto fallback;
        }
        TIMING_FUNC_END();
        return;
    }
    
fallback: {
    // 回退到原始实现
    const float* in_data = (const float*)input->data;
    float* out_data = (float*)output->data;
    int64_t size = input->size;
    
    const float sqrt_2 = 1.4142135623730951f;
    
    #pragma omp parallel for num_threads(ctx->num_threads)
    for (int64_t i = 0; i < size; i++) {
        float x = in_data[i];
        float erf_arg = x / sqrt_2;
        float erf_val = erff(erf_arg);
        out_data[i] = 0.5f * x * (1.0f + erf_val);
    }
    TIMING_FUNC_END();
}
}

#elif defined(USE_SWDNN)
// ===================== SW平台：swdnn实现 =====================
#include <omp.h>
#include "../../c_model/include/swdnn.h"

// 全局swdnn handle和描述符（单例模式）
static swdnnHandle_t g_act_handle = NULL;
static swdnnActivationDescriptor_t g_act_desc = NULL;
static swdnnTensorDescriptor_t g_act_xDesc = NULL;
static swdnnTensorDescriptor_t g_act_yDesc = NULL;
static int g_act_swdnn_initialized = 0;

// 初始化swdnn handle和描述符
static int init_act_swdnn() {
    if (g_act_swdnn_initialized) {
        return 0;
    }
    
    swdnnStatus_t status = swdnnCreate(&g_act_handle);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_eprintf( "ERROR: Failed to create swdnn handle for activation: %d\n", status);
        return -1;
    }
    
    status = swdnnCreateActivationDescriptor(&g_act_desc);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_eprintf( "ERROR: Failed to create activation descriptor: %d\n", status);
        swdnnDestroy(g_act_handle);
        g_act_handle = NULL;
        return -1;
    }
    
    status = swdnnCreateTensorDescriptor(&g_act_xDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_eprintf( "ERROR: Failed to create input tensor descriptor: %d\n", status);
        swdnnDestroyActivationDescriptor(g_act_desc);
        swdnnDestroy(g_act_handle);
        g_act_handle = NULL;
        g_act_desc = NULL;
        return -1;
    }
    
    status = swdnnCreateTensorDescriptor(&g_act_yDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_eprintf( "ERROR: Failed to create output tensor descriptor: %d\n", status);
        swdnnDestroyTensorDescriptor(g_act_xDesc);
        swdnnDestroyActivationDescriptor(g_act_desc);
        swdnnDestroy(g_act_handle);
        g_act_handle = NULL;
        g_act_desc = NULL;
        g_act_xDesc = NULL;
        return -1;
    }
    
    g_act_swdnn_initialized = 1;
    return 0;
}

// 清理swdnn资源
void cleanup_act_onednn() {
    if (g_act_yDesc != NULL) {
        swdnnDestroyTensorDescriptor(g_act_yDesc);
        g_act_yDesc = NULL;
    }
    if (g_act_xDesc != NULL) {
        swdnnDestroyTensorDescriptor(g_act_xDesc);
        g_act_xDesc = NULL;
    }
    if (g_act_desc != NULL) {
        swdnnDestroyActivationDescriptor(g_act_desc);
        g_act_desc = NULL;
    }
    if (g_act_handle != NULL) {
        swdnnDestroy(g_act_handle);
        g_act_handle = NULL;
    }
    g_act_swdnn_initialized = 0;
}

// GELU激活函数实现 (使用swdnn优化)
// PyTorch默认使用erf公式: GELU(x) = 0.5 * x * (1 + erf(x / sqrt(2)))
void op_gelu(const Tensor* input, Tensor* output, OpContext* ctx) {
    TIMING_FUNC_START();
    if (!input || !output || !input->data || !output->data) {
        fengwu_eprintf( "ERROR: NULL pointer in op_gelu!\n");
        TIMING_FUNC_END();
        return;
    }
    
    // 初始化全局handle和描述符
    if (init_act_swdnn() != 0) {
        fengwu_eprintf( "ERROR: Failed to initialize swdnn for activation\n");
        goto fallback;
    }
    
    swdnnStatus_t status;
    float alpha = 1.0f;
    float beta = 0.0f;
    
    // 设置输入tensor描述符
    if (input->ndim == 4) {
        status = swdnnSetTensor4dDescriptor(g_act_xDesc, SWDNN_TENSOR_NCHW, SWDNN_DATA_FLOAT,
                                            input->shape[0], input->shape[1],
                                            input->shape[2], input->shape[3]);
    } else if (input->ndim == 3) {
        // 3D tensor: [B, L, C] -> 视为 [B, C, L, 1]
        status = swdnnSetTensor4dDescriptor(g_act_xDesc, SWDNN_TENSOR_NCHW, SWDNN_DATA_FLOAT,
                                            input->shape[0], input->shape[2],
                                            input->shape[1], 1);
    } else if (input->ndim == 2) {
        // 2D tensor: [B, C] -> 视为 [B, C, 1, 1]
        status = swdnnSetTensor4dDescriptor(g_act_xDesc, SWDNN_TENSOR_NCHW, SWDNN_DATA_FLOAT,
                                            input->shape[0], input->shape[1], 1, 1);
    } else {
        fengwu_eprintf( "ERROR: Unsupported ndim=%d for GELU\n", input->ndim);
        goto fallback;
    }
    
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_eprintf( "ERROR: Failed to set input tensor descriptor: %d\n", status);
        goto fallback;
    }
    
    // 设置输出tensor描述符（与输入相同）
    if (input->ndim == 4) {
        status = swdnnSetTensor4dDescriptor(g_act_yDesc, SWDNN_TENSOR_NCHW, SWDNN_DATA_FLOAT,
                                            output->shape[0], output->shape[1],
                                            output->shape[2], output->shape[3]);
    } else if (input->ndim == 3) {
        status = swdnnSetTensor4dDescriptor(g_act_yDesc, SWDNN_TENSOR_NCHW, SWDNN_DATA_FLOAT,
                                            output->shape[0], output->shape[2],
                                            output->shape[1], 1);
    } else if (input->ndim == 2) {
        status = swdnnSetTensor4dDescriptor(g_act_yDesc, SWDNN_TENSOR_NCHW, SWDNN_DATA_FLOAT,
                                            output->shape[0], output->shape[1], 1, 1);
    }
    
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_eprintf( "ERROR: Failed to set output tensor descriptor: %d\n", status);
        goto fallback;
    }
    
    // 设置activation描述符为GELU
    status = swdnnSetActivationDescriptor(g_act_desc, SWDNN_ACTIVATION_GELU,
                                          SWDNN_NOT_PROGATE_NAN, 0.0);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_eprintf( "ERROR: Failed to set activation descriptor: %d\n", status);
        goto fallback;
    }
    
    // 执行GELU
    status = swdnnActivationForward(g_act_handle, g_act_desc, &alpha,
                                    g_act_xDesc, input->data, &beta,
                                    g_act_yDesc, output->data);
    
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_eprintf( "ERROR: Failed to execute GELU activation: %d\n", status);
        goto fallback;
    }
    
    TIMING_FUNC_END();
    return;
    
fallback: {
    // 回退到原始实现
    const float* in_data = (const float*)input->data;
    float* out_data = (float*)output->data;
    int64_t size = input->size;
    
    const float sqrt_2 = 1.4142135623730951f;  // sqrt(2)
    
    #pragma omp parallel for num_threads(ctx->num_threads)
    for (int64_t i = 0; i < size; i++) {
        float x = in_data[i];
        float erf_arg = x / sqrt_2;
        float erf_val = erff(erf_arg);
        out_data[i] = 0.5f * x * (1.0f + erf_val);
    }
    TIMING_FUNC_END();
}
}

#else
#error "No activation implementation selected. Please define USE_ONEDNN or USE_SWDNN"
#endif

// ===================== Softmax实现 =====================
#if defined(USE_ONEDNN)

// ==================== Softmax Primitive 缓存 ====================
// 缓存 oneDNN softmax primitive，避免每次调用都重新创建（432次/推理）
// 按 (ndims, dims[], axis) 做 key 匹配
#define SOFTMAX_CACHE_SIZE 16

typedef struct {
    int valid;
    int ndims;
    int64_t dims[DNNL_MAX_NDIMS];
    int axis;
    dnnl_primitive_t prim;
    dnnl_primitive_desc_t pd;
    dnnl_memory_desc_t src_md;
    dnnl_memory_desc_t dst_md;
    const_dnnl_memory_desc_t q_src_md;  /* 从 pd 查询，生命周期跟随 pd */
    const_dnnl_memory_desc_t q_dst_md;
} SoftmaxCacheEntry;

static SoftmaxCacheEntry g_softmax_cache[SOFTMAX_CACHE_SIZE];
static int g_softmax_cache_initialized = 0;

static void softmax_cache_init(void) {
    if (g_softmax_cache_initialized) return;
    memset(g_softmax_cache, 0, sizeof(g_softmax_cache));
    g_softmax_cache_initialized = 1;
}

/* 清理所有缓存条目（在 cleanup_act_onednn 中调用） */
static void softmax_cache_cleanup(void) {
    for (int i = 0; i < SOFTMAX_CACHE_SIZE; i++) {
        SoftmaxCacheEntry* e = &g_softmax_cache[i];
        if (e->valid) {
            if (e->prim) dnnl_primitive_destroy(e->prim);
            if (e->pd)   dnnl_primitive_desc_destroy(e->pd);
            if (e->dst_md) dnnl_memory_desc_destroy(e->dst_md);
            if (e->src_md) dnnl_memory_desc_destroy(e->src_md);
            e->valid = 0;
        }
    }
    g_softmax_cache_initialized = 0;
}

/* 查找或创建缓存条目，返回 NULL 表示失败 */
static SoftmaxCacheEntry* softmax_cache_get(int ndims, const dnnl_dims_t dims, int axis) {
    softmax_cache_init();
    /* 查找已有条目 */
    for (int i = 0; i < SOFTMAX_CACHE_SIZE; i++) {
        SoftmaxCacheEntry* e = &g_softmax_cache[i];
        if (!e->valid) continue;
        if (e->ndims != ndims || e->axis != axis) continue;
        int match = 1;
        for (int d = 0; d < ndims; d++) {
            if (e->dims[d] != dims[d]) { match = 0; break; }
        }
        if (match) return e;
    }
    /* 未命中，找空槽（简单 FIFO：覆盖第一个空槽或最旧的） */
    int slot = -1;
    for (int i = 0; i < SOFTMAX_CACHE_SIZE; i++) {
        if (!g_softmax_cache[i].valid) { slot = i; break; }
    }
    if (slot < 0) {
        /* 缓存满，淘汰 slot 0（简单策略） */
        SoftmaxCacheEntry* e = &g_softmax_cache[0];
        if (e->prim) dnnl_primitive_destroy(e->prim);
        if (e->pd)   dnnl_primitive_desc_destroy(e->pd);
        if (e->dst_md) dnnl_memory_desc_destroy(e->dst_md);
        if (e->src_md) dnnl_memory_desc_destroy(e->src_md);
        e->valid = 0;
        slot = 0;
    }
    SoftmaxCacheEntry* e = &g_softmax_cache[slot];
    memset(e, 0, sizeof(*e));

    dnnl_format_tag_t format_tag;
    if      (ndims == 4) format_tag = dnnl_nchw;
    else if (ndims == 3) format_tag = dnnl_abc;
    else if (ndims == 2) format_tag = dnnl_ab;
    else                 format_tag = dnnl_a;

    dnnl_status_t status;
    status = dnnl_memory_desc_create_with_tag(&e->src_md, ndims, dims, dnnl_f32, format_tag);
    if (status != dnnl_success) return NULL;
    status = dnnl_memory_desc_create_with_tag(&e->dst_md, ndims, dims, dnnl_f32, format_tag);
    if (status != dnnl_success) { dnnl_memory_desc_destroy(e->src_md); e->src_md = NULL; return NULL; }

    status = dnnl_softmax_forward_primitive_desc_create(
        &e->pd, g_act_engine, dnnl_forward_inference,
        dnnl_softmax_accurate, e->src_md, e->dst_md, axis, NULL);
    if (status != dnnl_success) {
        dnnl_memory_desc_destroy(e->dst_md); e->dst_md = NULL;
        dnnl_memory_desc_destroy(e->src_md); e->src_md = NULL;
        return NULL;
    }
    status = dnnl_primitive_create(&e->prim, e->pd);
    if (status != dnnl_success) {
        dnnl_primitive_desc_destroy(e->pd); e->pd = NULL;
        dnnl_memory_desc_destroy(e->dst_md); e->dst_md = NULL;
        dnnl_memory_desc_destroy(e->src_md); e->src_md = NULL;
        return NULL;
    }
    dnnl_primitive_desc_query(e->pd, dnnl_query_src_md, 0, &e->q_src_md);
    dnnl_primitive_desc_query(e->pd, dnnl_query_dst_md, 0, &e->q_dst_md);

    e->ndims = ndims;
    e->axis = axis;
    for (int d = 0; d < ndims; d++) e->dims[d] = dims[d];
    e->valid = 1;
    return e;
}

// 920F/X86平台：使用oneDNN优化（带 primitive 缓存）
void op_softmax(const Tensor* input, Tensor* output, int32_t dim, OpContext* ctx) {
    TIMING_FUNC_START();
    if (!input || !output || !input->data || !output->data) {
        fengwu_eprintf( "ERROR: NULL pointer in op_softmax!\n");
        TIMING_FUNC_END();
        return;
    }

    if (init_act_onednn() != 0) {
        fengwu_eprintf( "ERROR: Failed to initialize oneDNN for softmax\n");
        goto softmax_fallback;
    }

    {
        int ndims = input->ndim;
        dnnl_dims_t dims;
        for (int32_t i = 0; i < ndims; i++) dims[i] = input->shape[i];

        SoftmaxCacheEntry* ce = softmax_cache_get(ndims, dims, (int)dim);
        if (!ce) {
            fengwu_eprintf( "WARNING: softmax cache miss & create failed, fallback\n");
            goto softmax_fallback;
        }

        /* 只需创建轻量的 memory 对象（wrap 用户指针）并执行 */
        dnnl_memory_t src_mem = NULL, dst_mem = NULL;
        dnnl_memory_create(&src_mem, ce->q_src_md, g_act_engine, (void*)input->data);
        dnnl_memory_create(&dst_mem, ce->q_dst_md, g_act_engine, (void*)output->data);

        dnnl_exec_arg_t args[] = {
            {DNNL_ARG_SRC, src_mem},
            {DNNL_ARG_DST, dst_mem},
        };
        dnnl_status_t status = dnnl_primitive_execute(ce->prim, g_act_stream, 2, args);
        dnnl_stream_wait(g_act_stream);

        dnnl_memory_destroy(dst_mem);
        dnnl_memory_destroy(src_mem);

        if (status != dnnl_success) {
            fengwu_eprintf( "ERROR: softmax execute failed: %d\n", status);
            goto softmax_fallback;
        }
        TIMING_FUNC_END();
        return;
    }

softmax_fallback: {
    // 回退到原始实现（double精度 + Kahan求和）
    const float* in_data = (const float*)input->data;
    float* out_data = (float*)output->data;
    int64_t outer_size = 1;
    for (int32_t i = 0; i < dim; i++) outer_size *= input->shape[i];
    int64_t inner_size = input->shape[dim];

    #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
    for (int64_t i = 0; i < outer_size; i++) {
        const float* in_ptr = in_data + i * inner_size;
        float* out_ptr = out_data + i * inner_size;
        double max_val = (double)in_ptr[0];
        for (int64_t j = 1; j < inner_size; j++) {
            double val = (double)in_ptr[j];
            if (val > max_val) max_val = val;
        }
        double sum = 0.0, c_sum = 0.0;
        for (int64_t j = 0; j < inner_size; j++) {
            double exp_val = exp((double)in_ptr[j] - max_val);
            out_ptr[j] = (float)exp_val;
            double y = exp_val - c_sum;
            double t = sum + y;
            c_sum = (t - sum) - y;
            sum = t;
        }
        double inv_sum = 1.0 / sum;
        for (int64_t j = 0; j < inner_size; j++)
            out_ptr[j] = (float)((double)out_ptr[j] * inv_sum);
    }
    TIMING_FUNC_END();
}
}

#elif defined(USE_SWDNN)
// SW平台：保留原始实现（double精度 + Kahan求和）
void op_softmax(const Tensor* input, Tensor* output, int32_t dim, OpContext* ctx) {
    const float* in_data = (const float*)input->data;
    float* out_data = (float*)output->data;
    int64_t outer_size = 1;
    for (int32_t i = 0; i < dim; i++) outer_size *= input->shape[i];
    int64_t inner_size = input->shape[dim];

    #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
    for (int64_t i = 0; i < outer_size; i++) {
        const float* in_ptr = in_data + i * inner_size;
        float* out_ptr = out_data + i * inner_size;
        double max_val = (double)in_ptr[0];
        for (int64_t j = 1; j < inner_size; j++) {
            double val = (double)in_ptr[j];
            if (val > max_val) max_val = val;
        }
        double sum = 0.0, c_sum = 0.0;
        for (int64_t j = 0; j < inner_size; j++) {
            double exp_val = exp((double)in_ptr[j] - max_val);
            out_ptr[j] = (float)exp_val;
            double y = exp_val - c_sum;
            double t = sum + y;
            c_sum = (t - sum) - y;
            sum = t;
        }
        double inv_sum = 1.0 / sum;
        for (int64_t j = 0; j < inner_size; j++)
            out_ptr[j] = (float)((double)out_ptr[j] * inv_sum);
    }
}
#endif

// Dropout (推理时直接返回)
void op_dropout(const Tensor* input, Tensor* output, float p, OpContext* ctx) {
    // 推理模式下dropout不做任何操作
    if (input->data != output->data) {
        memcpy(output->data, input->data, input->size * tensor_element_size(input->dtype));
    }
}

// 融合的Linear + GELU
void op_linear_gelu(const Tensor* input, const Tensor* weight, const Tensor* bias,
                    const Tensor* weight_T, Tensor* output, OpContext* ctx) {
    TIMING_FUNC_START();
    // 先做Linear
    int64_t B = input->shape[0];
    int64_t L = 1;
    for (int32_t i = 1; i < input->ndim - 1; i++) {
        L *= input->shape[i];
    }
    int64_t C_in = input->shape[input->ndim - 1];
    // weight: [C_out, C_in] (PyTorch格式), weight_T: [C_in, C_out] (预转置)
    // 如果 weight 为 NULL（已被预转置释放），从 weight_T 推导 C_out
    int64_t C_out = weight ? weight->shape[0] : weight_T->shape[1];
    
    Tensor* weight_T_alloc = NULL;
    const Tensor* w_T_use = weight_T;
    
    if (!w_T_use) {
        // 回退路径：动态转置（兼容旧调用路径）
        weight_T_alloc = tensor_create((int64_t[]){C_in, C_out}, 2, DTYPE_FP32, ctx->numa_node);
        const float* w_src = (const float*)weight->data;
        float* w_dst = (float*)weight_T_alloc->data;
        
        #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
        for (int64_t i = 0; i < C_out; i++) {
            for (int64_t j = 0; j < C_in; j++) {
                w_dst[j * C_out + i] = w_src[i * C_in + j];
            }
        }
        w_T_use = weight_T_alloc;
    }
    
    // Reshape为2D
    int64_t matmul_shape_a[] = {B * L, C_in};
    int64_t matmul_shape_b[] = {C_in, C_out};
    int64_t matmul_shape_c[] = {B * L, C_out};
    
    Tensor temp_a = {(void*)input->data, matmul_shape_a, NULL, 2, DTYPE_FP32, B * L * C_in, -1, 0};
    Tensor temp_b = {(void*)w_T_use->data, matmul_shape_b, NULL, 2, DTYPE_FP32, C_in * C_out, -1, 0};
    Tensor temp_c = {output->data, matmul_shape_c, NULL, 2, DTYPE_FP32, B * L * C_out, -1, 0};
    
    op_matmul(&temp_a, &temp_b, &temp_c, ctx);
    
    // 仅在回退路径时释放动态转置的权重
    if (weight_T_alloc) {
        tensor_destroy(weight_T_alloc);
    }
    
#if defined(OGELU)
    // 加bias
    if (bias) {
        const float* bias_data = (const float*)bias->data;
        float* out_data = (float*)output->data;

        #pragma omp parallel for num_threads(ctx->num_threads)
        for (int64_t i = 0; i < B * L; i++) {
            for (int64_t c = 0; c < C_out; c++) {
                out_data[i * C_out + c] += bias_data[c];
            }
        }
    }

    // 应用GELU
    op_gelu(output, output, ctx);
#else
    // 加bias并应用GELU
    if (bias) {
        const float* bias_data = (const float*)bias->data;
        float* out_data = (float*)output->data;

        // PyTorch GELU使用erf公式: GELU(x) = 0.5 * x * (1 + erf(x / sqrt(2)))
        const float sqrt_2 = 1.4142135623730951f;  // sqrt(2)

        // 使用double累加提高精度，减少累计误差
        #pragma omp parallel for num_threads(ctx->num_threads)
        for (int64_t i = 0; i < B * L; i++) {
            for (int64_t c = 0; c < C_out; c++) {
                float x = out_data[i * C_out + c] + bias_data[c];
                float erf_arg = x / sqrt_2;
                float erf_val = erff(erf_arg);  // 使用erf函数，与PyTorch一致
                out_data[i * C_out + c] = 0.5f * x * (1.0f + erf_val);
            }
        }
    } else {
        // 只应用GELU
        op_gelu(output, output, ctx);
    }
#endif

    TIMING_FUNC_END();
}
