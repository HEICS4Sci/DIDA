#include "operators.h"
#include "timing.h"
#include "arch_config.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "fengwu_log.h"

#if defined(USE_ONEDNN)
// ===================== 920F平台：oneDNN实现 =====================
#include <dnnl.h>

// 全局oneDNN引擎和流（单例模式）
static dnnl_engine_t g_conv_engine = NULL;
static dnnl_stream_t g_conv_stream = NULL;
static int g_conv_onednn_initialized = 0;

// ==================== Conv Primitive 缓存 ====================
// 缓存 oneDNN conv/deconv primitive，避免每次调用都重新创建
// conv2d 在 encoder patch_embed 中调用（少量），conv_transpose2d 在 decoder 中调用 6 次
#define CONV_CACHE_SIZE 16

typedef struct {
    int valid;
    int is_deconv;                      /* 0=conv2d, 1=conv_transpose2d */
    int64_t src_dims[4];
    int64_t weights_dims[4];
    int64_t dst_dims[4];
    int has_bias;
    int32_t stride_h, stride_w;
    int32_t pad_h, pad_w;
    dnnl_primitive_t prim;
    dnnl_primitive_desc_t pd;
    dnnl_memory_desc_t src_md;
    dnnl_memory_desc_t weights_md;
    dnnl_memory_desc_t bias_md;         /* NULL if no bias */
    dnnl_memory_desc_t dst_md;
    const_dnnl_memory_desc_t q_src_md;
    const_dnnl_memory_desc_t q_weights_md;
    const_dnnl_memory_desc_t q_dst_md;
} ConvCacheEntry;

static ConvCacheEntry g_conv_cache[CONV_CACHE_SIZE];
static int g_conv_cache_initialized = 0;

static void conv_cache_init(void) {
    if (g_conv_cache_initialized) return;
    memset(g_conv_cache, 0, sizeof(g_conv_cache));
    g_conv_cache_initialized = 1;
}

static void conv_cache_entry_destroy(ConvCacheEntry* e) {
    if (!e->valid) return;
    if (e->prim) dnnl_primitive_destroy(e->prim);
    if (e->pd)   dnnl_primitive_desc_destroy(e->pd);
    if (e->dst_md) dnnl_memory_desc_destroy(e->dst_md);
    if (e->bias_md) dnnl_memory_desc_destroy(e->bias_md);
    if (e->weights_md) dnnl_memory_desc_destroy(e->weights_md);
    if (e->src_md) dnnl_memory_desc_destroy(e->src_md);
    memset(e, 0, sizeof(*e));
}

static void conv_cache_cleanup(void) {
    for (int i = 0; i < CONV_CACHE_SIZE; i++)
        conv_cache_entry_destroy(&g_conv_cache[i]);
    g_conv_cache_initialized = 0;
}

static int dims4_eq(const int64_t a[4], const int64_t b[4]) {
    return a[0]==b[0] && a[1]==b[1] && a[2]==b[2] && a[3]==b[3];
}

/* 查找缓存条目（仅匹配，不创建） */
static ConvCacheEntry* conv_cache_find(int is_deconv,
    const int64_t src_dims[4], const int64_t weights_dims[4], const int64_t dst_dims[4],
    int has_bias, int32_t stride_h, int32_t stride_w, int32_t pad_h, int32_t pad_w)
{
    conv_cache_init();
    for (int i = 0; i < CONV_CACHE_SIZE; i++) {
        ConvCacheEntry* e = &g_conv_cache[i];
        if (!e->valid) continue;
        if (e->is_deconv != is_deconv) continue;
        if (!dims4_eq(e->src_dims, src_dims)) continue;
        if (!dims4_eq(e->weights_dims, weights_dims)) continue;
        if (!dims4_eq(e->dst_dims, dst_dims)) continue;
        if (e->has_bias != has_bias) continue;
        if (e->stride_h != stride_h || e->stride_w != stride_w) continue;
        if (e->pad_h != pad_h || e->pad_w != pad_w) continue;
        return e;
    }
    return NULL;
}

/* 分配一个空槽 */
static ConvCacheEntry* conv_cache_alloc_slot(void) {
    conv_cache_init();
    for (int i = 0; i < CONV_CACHE_SIZE; i++) {
        if (!g_conv_cache[i].valid) return &g_conv_cache[i];
    }
    /* 满了，淘汰 slot 0 */
    conv_cache_entry_destroy(&g_conv_cache[0]);
    return &g_conv_cache[0];
}

// 初始化oneDNN引擎和流
static int init_conv_onednn() {
    if (g_conv_onednn_initialized) {
        return 0;
    }
    
    dnnl_status_t status = dnnl_engine_create(&g_conv_engine, dnnl_cpu, 0);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create oneDNN engine for conv: %d\n", status);
        return -1;
    }
    
    status = dnnl_stream_create(&g_conv_stream, g_conv_engine, dnnl_stream_default_flags);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create oneDNN stream for conv: %d\n", status);
        dnnl_engine_destroy(g_conv_engine);
        g_conv_engine = NULL;
        return -1;
    }
    
    g_conv_onednn_initialized = 1;
    return 0;
}

// 清理oneDNN资源
void cleanup_conv_onednn() {
    conv_cache_cleanup();
    if (g_conv_stream != NULL) {
        dnnl_stream_destroy(g_conv_stream);
        g_conv_stream = NULL;
    }
    if (g_conv_engine != NULL) {
        dnnl_engine_destroy(g_conv_engine);
        g_conv_engine = NULL;
    }
    g_conv_onednn_initialized = 0;
}

/* 主线程预热 */
void op_onednn_warmup_conv(void) {
    (void)init_conv_onednn();
}

// oneDNN卷积实现（带 primitive 缓存）
void op_conv2d(const Tensor* input, const Tensor* weight, const Tensor* bias,
               Tensor* output, int32_t stride_h, int32_t stride_w,
               int32_t pad_h, int32_t pad_w, OpContext* ctx) {
    TIMING_FUNC_START();
    
    if (init_conv_onednn() != 0) {
        fengwu_eprintf( "ERROR: Failed to initialize oneDNN for conv\n");
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    dnnl_status_t status;
    int64_t src_dims[4] = {input->shape[0], input->shape[1], input->shape[2], input->shape[3]};
    int64_t weights_dims[4] = {weight->shape[0], weight->shape[1], weight->shape[2], weight->shape[3]};
    int64_t dst_dims[4] = {output->shape[0], output->shape[1], output->shape[2], output->shape[3]};
    int has_bias = (bias != NULL) ? 1 : 0;

    ConvCacheEntry* ce = conv_cache_find(0, src_dims, weights_dims, dst_dims,
                                          has_bias, stride_h, stride_w, pad_h, pad_w);
    if (!ce) {
        /* 缓存未命中，创建新条目 */
        ce = conv_cache_alloc_slot();
        memset(ce, 0, sizeof(*ce));

        dnnl_dims_t sd = {src_dims[0], src_dims[1], src_dims[2], src_dims[3]};
        dnnl_dims_t wd = {weights_dims[0], weights_dims[1], weights_dims[2], weights_dims[3]};
        dnnl_dims_t bd = {weights_dims[0]};
        dnnl_dims_t dd = {dst_dims[0], dst_dims[1], dst_dims[2], dst_dims[3]};

        status = dnnl_memory_desc_create_with_tag(&ce->src_md, 4, sd, dnnl_f32, dnnl_nchw);
        if (status != dnnl_success) { fengwu_eprintf("ERROR: conv src_md: %d\n", status); goto conv2d_fail; }
        status = dnnl_memory_desc_create_with_tag(&ce->weights_md, 4, wd, dnnl_f32, dnnl_oihw);
        if (status != dnnl_success) { fengwu_eprintf("ERROR: conv weights_md: %d\n", status); goto conv2d_fail; }
        if (has_bias) {
            status = dnnl_memory_desc_create_with_tag(&ce->bias_md, 1, bd, dnnl_f32, dnnl_x);
            if (status != dnnl_success) { fengwu_eprintf("ERROR: conv bias_md: %d\n", status); goto conv2d_fail; }
        }
        status = dnnl_memory_desc_create_with_tag(&ce->dst_md, 4, dd, dnnl_f32, dnnl_nchw);
        if (status != dnnl_success) { fengwu_eprintf("ERROR: conv dst_md: %d\n", status); goto conv2d_fail; }

        dnnl_dims_t strides = {stride_h, stride_w};
        dnnl_dims_t padding_l = {pad_h, pad_w};
        dnnl_dims_t padding_r = {pad_h, pad_w};
        dnnl_dims_t dilation = {0, 0};

        status = dnnl_convolution_forward_primitive_desc_create(
            &ce->pd, g_conv_engine, dnnl_forward_inference, dnnl_convolution_direct,
            ce->src_md, ce->weights_md, has_bias ? ce->bias_md : NULL, ce->dst_md,
            strides, dilation, padding_l, padding_r, NULL);
        if (status != dnnl_success) { fengwu_eprintf("ERROR: conv pd: %d\n", status); goto conv2d_fail; }

        status = dnnl_primitive_create(&ce->prim, ce->pd);
        if (status != dnnl_success) { fengwu_eprintf("ERROR: conv prim: %d\n", status); goto conv2d_fail; }

        dnnl_primitive_desc_query(ce->pd, dnnl_query_src_md, 0, &ce->q_src_md);
        dnnl_primitive_desc_query(ce->pd, dnnl_query_weights_md, 0, &ce->q_weights_md);
        dnnl_primitive_desc_query(ce->pd, dnnl_query_dst_md, 0, &ce->q_dst_md);

        ce->is_deconv = 0;
        ce->has_bias = has_bias;
        ce->stride_h = stride_h; ce->stride_w = stride_w;
        ce->pad_h = pad_h; ce->pad_w = pad_w;
        memcpy(ce->src_dims, src_dims, sizeof(src_dims));
        memcpy(ce->weights_dims, weights_dims, sizeof(weights_dims));
        memcpy(ce->dst_dims, dst_dims, sizeof(dst_dims));
        ce->valid = 1;
    }

    /* 执行：只创建轻量 memory wrapper */
    {
        dnnl_memory_t src_mem, weights_mem, bias_mem = NULL, dst_mem;
        dnnl_memory_create(&src_mem, ce->q_src_md, g_conv_engine, input->data);
        dnnl_memory_create(&weights_mem, ce->q_weights_md, g_conv_engine, (void*)weight->data);
        if (has_bias)
            dnnl_memory_create(&bias_mem, ce->bias_md, g_conv_engine, (void*)bias->data);
        dnnl_memory_create(&dst_mem, ce->q_dst_md, g_conv_engine, output->data);

        dnnl_exec_arg_t args[4];
        int num_args = 0;
        args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_SRC, src_mem};
        args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_WEIGHTS, weights_mem};
        if (has_bias) args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_BIAS, bias_mem};
        args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_DST, dst_mem};

        status = dnnl_primitive_execute(ce->prim, g_conv_stream, num_args, args);
        if (status != dnnl_success) fengwu_eprintf("ERROR: conv execute: %d\n", status);
        dnnl_stream_wait(g_conv_stream);

        dnnl_memory_destroy(dst_mem);
        if (bias_mem) dnnl_memory_destroy(bias_mem);
        dnnl_memory_destroy(weights_mem);
        dnnl_memory_destroy(src_mem);
    }
    TIMING_FUNC_END();
    return;

conv2d_fail:
    /* 创建缓存条目失败，清理半成品 */
    if (ce->dst_md) { dnnl_memory_desc_destroy(ce->dst_md); ce->dst_md = NULL; }
    if (ce->bias_md) { dnnl_memory_desc_destroy(ce->bias_md); ce->bias_md = NULL; }
    if (ce->weights_md) { dnnl_memory_desc_destroy(ce->weights_md); ce->weights_md = NULL; }
    if (ce->src_md) { dnnl_memory_desc_destroy(ce->src_md); ce->src_md = NULL; }
    if (ce->pd) { dnnl_primitive_desc_destroy(ce->pd); ce->pd = NULL; }
    memset(output->data, 0, output->size * sizeof(float));
    TIMING_FUNC_END();
}

// 转置卷积实现
// 转置卷积实现（带 primitive 缓存）
void op_conv_transpose2d(const Tensor* input, const Tensor* weight, const Tensor* bias,
                         Tensor* output, int32_t stride_h, int32_t stride_w,
                         int32_t pad_h, int32_t pad_w, OpContext* ctx) {
    if (init_conv_onednn() != 0) {
        fengwu_eprintf( "ERROR: Failed to initialize oneDNN for conv_transpose\n");
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    dnnl_status_t status;
    int64_t src_dims[4] = {input->shape[0], input->shape[1], input->shape[2], input->shape[3]};
    /* oneDNN deconv dims 约定: {OC, IC, kH, kW}，但实际内存是 PyTorch 的 [IC, OC, kH, kW] */
    int64_t weights_dims[4] = {weight->shape[1], weight->shape[0], weight->shape[2], weight->shape[3]};
    int64_t dst_dims[4] = {output->shape[0], output->shape[1], output->shape[2], output->shape[3]};
    int has_bias = (bias != NULL) ? 1 : 0;

    ConvCacheEntry* ce = conv_cache_find(1, src_dims, weights_dims, dst_dims,
                                          has_bias, stride_h, stride_w, pad_h, pad_w);
    if (!ce) {
        /* 缓存未命中，创建新条目 */
        ce = conv_cache_alloc_slot();
        memset(ce, 0, sizeof(*ce));

        dnnl_dims_t sd = {src_dims[0], src_dims[1], src_dims[2], src_dims[3]};
        dnnl_dims_t wd = {weights_dims[0], weights_dims[1], weights_dims[2], weights_dims[3]};
        dnnl_dims_t bd = {weights_dims[0]};  /* OC = weight->shape[1] */
        dnnl_dims_t dd = {dst_dims[0], dst_dims[1], dst_dims[2], dst_dims[3]};

        status = dnnl_memory_desc_create_with_tag(&ce->src_md, 4, sd, dnnl_f32, dnnl_nchw);
        if (status != dnnl_success) { fengwu_eprintf("ERROR: deconv src_md: %d\n", status); goto deconv_fail; }
        /* dnnl_iohw: 内存布局 [IC, OC, kH, kW]，与 PyTorch ConvTranspose2d 权重一致 */
        status = dnnl_memory_desc_create_with_tag(&ce->weights_md, 4, wd, dnnl_f32, dnnl_iohw);
        if (status != dnnl_success) { fengwu_eprintf("ERROR: deconv weights_md: %d\n", status); goto deconv_fail; }
        if (has_bias) {
            status = dnnl_memory_desc_create_with_tag(&ce->bias_md, 1, bd, dnnl_f32, dnnl_x);
            if (status != dnnl_success) { fengwu_eprintf("ERROR: deconv bias_md: %d\n", status); goto deconv_fail; }
        }
        status = dnnl_memory_desc_create_with_tag(&ce->dst_md, 4, dd, dnnl_f32, dnnl_nchw);
        if (status != dnnl_success) { fengwu_eprintf("ERROR: deconv dst_md: %d\n", status); goto deconv_fail; }

        dnnl_dims_t strides = {stride_h, stride_w};
        dnnl_dims_t padding = {pad_h, pad_w};
        dnnl_dims_t dilation = {0, 0};

        status = dnnl_deconvolution_forward_primitive_desc_create(
            &ce->pd, g_conv_engine, dnnl_forward_inference, dnnl_deconvolution_direct,
            ce->src_md, ce->weights_md, has_bias ? ce->bias_md : NULL, ce->dst_md,
            strides, dilation, padding, padding, NULL);
        if (status != dnnl_success) { fengwu_eprintf("ERROR: deconv pd: %d\n", status); goto deconv_fail; }

        status = dnnl_primitive_create(&ce->prim, ce->pd);
        if (status != dnnl_success) { fengwu_eprintf("ERROR: deconv prim: %d\n", status); goto deconv_fail; }

        dnnl_primitive_desc_query(ce->pd, dnnl_query_src_md, 0, &ce->q_src_md);
        dnnl_primitive_desc_query(ce->pd, dnnl_query_weights_md, 0, &ce->q_weights_md);
        dnnl_primitive_desc_query(ce->pd, dnnl_query_dst_md, 0, &ce->q_dst_md);

        ce->is_deconv = 1;
        ce->has_bias = has_bias;
        ce->stride_h = stride_h; ce->stride_w = stride_w;
        ce->pad_h = pad_h; ce->pad_w = pad_w;
        memcpy(ce->src_dims, src_dims, sizeof(src_dims));
        memcpy(ce->weights_dims, weights_dims, sizeof(weights_dims));
        memcpy(ce->dst_dims, dst_dims, sizeof(dst_dims));
        ce->valid = 1;
    }

    /* 执行 */
    {
        dnnl_memory_t src_mem, weights_mem, bias_mem = NULL, dst_mem;
        dnnl_memory_create(&src_mem, ce->q_src_md, g_conv_engine, input->data);
        dnnl_memory_create(&weights_mem, ce->q_weights_md, g_conv_engine, (void*)weight->data);
        if (has_bias)
            dnnl_memory_create(&bias_mem, ce->bias_md, g_conv_engine, (void*)bias->data);
        dnnl_memory_create(&dst_mem, ce->q_dst_md, g_conv_engine, output->data);

        dnnl_exec_arg_t args[4];
        int num_args = 0;
        args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_SRC, src_mem};
        args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_WEIGHTS, weights_mem};
        if (bias_mem) args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_BIAS, bias_mem};
        args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_DST, dst_mem};

        status = dnnl_primitive_execute(ce->prim, g_conv_stream, num_args, args);
        if (status != dnnl_success) fengwu_eprintf("ERROR: deconv execute: %d\n", status);
        dnnl_stream_wait(g_conv_stream);

        dnnl_memory_destroy(dst_mem);
        if (bias_mem) dnnl_memory_destroy(bias_mem);
        dnnl_memory_destroy(weights_mem);
        dnnl_memory_destroy(src_mem);
    }
    return;

deconv_fail:
    if (ce->dst_md) { dnnl_memory_desc_destroy(ce->dst_md); ce->dst_md = NULL; }
    if (ce->bias_md) { dnnl_memory_desc_destroy(ce->bias_md); ce->bias_md = NULL; }
    if (ce->weights_md) { dnnl_memory_desc_destroy(ce->weights_md); ce->weights_md = NULL; }
    if (ce->src_md) { dnnl_memory_desc_destroy(ce->src_md); ce->src_md = NULL; }
    if (ce->pd) { dnnl_primitive_desc_destroy(ce->pd); ce->pd = NULL; }
    memset(output->data, 0, output->size * sizeof(float));
}

#elif defined(USE_SWDNN)
// ===================== SW平台：swdnn实现 =====================
#include "../../c_model/include/swdnn.h"
#include <stdint.h>
#include <assert.h>
#include <math.h>
#include <omp.h>
#include <stdlib.h>
#include <stdio.h>

/* ========== 与 c_model/layers.h 一致的卷积参数与常量 ========== */
#define CONV_DILATION  1
#define CONV_GROUP     1

typedef struct ConvParaStruct {
    int N;
    int Ci;
    int Hi;
    int Wi;
    int Co;
    int Ho;
    int Wo;
    int group;
    int Kh;
    int Kw;
} ConvPara;
typedef struct ConvParaStruct *ConvPara_t;

/* 与 c_model layers.h 中 comp_outshape 一致 */
static void comp_outshape(int Hi, int Wi, int Khw, int Pad, int Stride, int *Ho, int *Wo) {
    *Ho = (Hi + Pad * 2 - CONV_DILATION * (Khw - 1) - 1) / Stride + 1;
    *Wo = (Wi + Pad * 2 - CONV_DILATION * (Khw - 1) - 1) / Stride + 1;
}

/* get_blocks 由 swdnn 库提供，用于 GEMM 分块 */
extern void get_blocks(int M, int N, int K, int *bM, int *bN, int *bK, int *kernel_type);

/*
 * 与 c_model/model/layers.c 中 get_conv_block_size 完全一致的实现。
 * 根据 ConvPara 计算 im2col 与 gemm 所需缓冲区大小，并设置指针。
 * 要求 ptr_malloc_size >= col_buffer_size + gemm_buffer_size。
 */
static void get_conv_block_size(const ConvPara_t p, const float *ptr, int64_t ptr_malloc_size,
                                int64_t *im2col_malloc_size, int64_t *gemm_malloc_size,
                                float **gemm_malloc_ptr, float **im2col_malloc_ptr) {
    int64_t col_buffer_size = (int64_t)(p->Ci / p->group) * 1 * p->Kh * p->Kw * p->Ho * p->Wo;
    int gemm_M = p->Co;
    int gemm_N = p->Ho * p->Wo;
    int gemm_K = (p->Ci / p->group) * 1 * p->Kh * p->Kw;
    int bM, bN, bK, kernel_type;
    get_blocks(gemm_M, gemm_N, gemm_K, &bM, &bN, &bK, &kernel_type);
    int Mend = ((gemm_M + bM - 1) / bM) * bM;
    int Nend = ((gemm_N + bN - 1) / bN) * bN;
    int Kend = ((gemm_K + bK - 1) / bK) * bK;
    int64_t gemm_buffer_size = 0;
    if (Mend > gemm_M || Kend > gemm_K) gemm_buffer_size += (int64_t)Mend * Kend;
    if (Nend > gemm_N || Kend > gemm_K) gemm_buffer_size += (int64_t)Nend * Kend;
    if (Mend > gemm_M || Nend > gemm_N) gemm_buffer_size += (int64_t)Mend * Nend;

    *im2col_malloc_size = col_buffer_size;
    *gemm_malloc_size = gemm_buffer_size;
    assert(ptr_malloc_size >= (col_buffer_size + gemm_buffer_size));
    *im2col_malloc_ptr = (float *)ptr;
    *gemm_malloc_ptr = (float *)ptr + col_buffer_size;
}

/*
 * 仅计算卷积所需 workspace 总大小（元素个数），用于先分配再调用 get_conv_block_size。
 * 与 get_conv_block_size 内部公式一致。
 */
static void get_conv_workspace_size(const ConvPara_t p, int64_t *im2col_size, int64_t *gemm_size) {
    int64_t col_buffer_size = (int64_t)(p->Ci / p->group) * 1 * p->Kh * p->Kw * p->Ho * p->Wo;
    int gemm_M = p->Co;
    int gemm_N = p->Ho * p->Wo;
    int gemm_K = (p->Ci / p->group) * 1 * p->Kh * p->Kw;
    int bM, bN, bK, kernel_type;
    get_blocks(gemm_M, gemm_N, gemm_K, &bM, &bN, &bK, &kernel_type);
    int Mend = ((gemm_M + bM - 1) / bM) * bM;
    int Nend = ((gemm_N + bN - 1) / bN) * bN;
    int Kend = ((gemm_K + bK - 1) / bK) * bK;
    int64_t gemm_buffer_size = 0;
    if (Mend > gemm_M || Kend > gemm_K) gemm_buffer_size += (int64_t)Mend * Kend;
    if (Nend > gemm_N || Kend > gemm_K) gemm_buffer_size += (int64_t)Nend * Kend;
    if (Mend > gemm_M || Nend > gemm_N) gemm_buffer_size += (int64_t)Mend * Nend;

    *im2col_size = col_buffer_size;
    *gemm_size = gemm_buffer_size;
}

/*
 * 反卷积（deconv/col2im）workspace 大小计算。
 * swdnn deconv 内部的 col_buffer_size = Co * Kh * Kw * Hi * Wi
 * 即以输出通道×核×输入空间为基准，与正卷积方向相反。
 * gemm 维度同理：M=Ci, N=Hi*Wi, K=Co*Kh*Kw
 */
static void get_deconv_workspace_size(const ConvPara_t p, int64_t *im2col_size, int64_t *gemm_size) {
    /* col2im buffer: Co * Kh * Kw * Hi * Wi */
    int64_t col_buffer_size = (int64_t)(p->Co / p->group) * p->Kh * p->Kw * p->Hi * p->Wi;
    int gemm_M = p->Ci;
    int gemm_N = p->Hi * p->Wi;
    int gemm_K = (p->Co / p->group) * p->Kh * p->Kw;
    int bM, bN, bK, kernel_type;
    get_blocks(gemm_M, gemm_N, gemm_K, &bM, &bN, &bK, &kernel_type);
    int Mend = ((gemm_M + bM - 1) / bM) * bM;
    int Nend = ((gemm_N + bN - 1) / bN) * bN;
    int Kend = ((gemm_K + bK - 1) / bK) * bK;
    int64_t gemm_buffer_size = 0;
    if (Mend > gemm_M || Kend > gemm_K) gemm_buffer_size += (int64_t)Mend * Kend;
    if (Nend > gemm_N || Kend > gemm_K) gemm_buffer_size += (int64_t)Nend * Kend;
    if (Mend > gemm_M || Nend > gemm_N) gemm_buffer_size += (int64_t)Mend * Nend;

    *im2col_size = col_buffer_size;
    *gemm_size = gemm_buffer_size;
}

/* ========== 全局 SWDNN 描述符（与 c_model 单 handle/多 descriptor 用法对应） ========== */
static swdnnHandle_t g_conv_handle = NULL;
static swdnnTensorDescriptor_t g_xDesc = NULL;
static swdnnTensorDescriptor_t g_yDesc = NULL;
static swdnnTensorDescriptor_t g_bDesc = NULL;
static swdnnFilterDescriptor_t g_wDesc = NULL;
static swdnnConvolutionDescriptor_t g_convDesc = NULL;
static swdnnDeconvolutionDescriptor_t g_deconvDesc = NULL;
static int g_conv_swdnn_initialized = 0;
static omp_lock_t g_init_lock;

static void init_lock_once(void) {
    static int lock_initialized = 0;
#pragma omp critical
    {
        if (!lock_initialized) {
            omp_init_lock(&g_init_lock);
            lock_initialized = 1;
        }
    }
}

static int init_conv_swdnn(void) {
    int init_result = 0;
    swdnnStatus_t status;

    if (g_conv_swdnn_initialized)
        return 0;

    init_lock_once();
    omp_set_lock(&g_init_lock);
    if (g_conv_swdnn_initialized) {
        omp_unset_lock(&g_init_lock);
        return 0;
    }

    status = swdnnCreate(&g_conv_handle);
    if (status != SWDNN_STATUS_SUCCESS) {
#pragma omp master
        { fengwu_eprintf( "ERROR: swdnnCreate failed: %d\n", status); }
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateTensorDescriptor(&g_xDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroy(g_conv_handle);
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateTensorDescriptor(&g_yDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroyTensorDescriptor(g_xDesc);
        swdnnDestroy(g_conv_handle);
        g_xDesc = NULL;
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateTensorDescriptor(&g_bDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroyTensorDescriptor(g_yDesc);
        swdnnDestroyTensorDescriptor(g_xDesc);
        swdnnDestroy(g_conv_handle);
        g_yDesc = g_xDesc = NULL;
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateFilterDescriptor(&g_wDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroyTensorDescriptor(g_bDesc);
        swdnnDestroyTensorDescriptor(g_yDesc);
        swdnnDestroyTensorDescriptor(g_xDesc);
        swdnnDestroy(g_conv_handle);
        g_bDesc = g_yDesc = g_xDesc = NULL;
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateConvolutionDescriptor(&g_convDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroyFilterDescriptor(g_wDesc);
        swdnnDestroyTensorDescriptor(g_bDesc);
        swdnnDestroyTensorDescriptor(g_yDesc);
        swdnnDestroyTensorDescriptor(g_xDesc);
        swdnnDestroy(g_conv_handle);
        g_wDesc = g_bDesc = g_yDesc = g_xDesc = NULL;
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateDeconvolutionDescriptor(&g_deconvDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroyConvolutionDescriptor(g_convDesc);
        swdnnDestroyFilterDescriptor(g_wDesc);
        swdnnDestroyTensorDescriptor(g_bDesc);
        swdnnDestroyTensorDescriptor(g_yDesc);
        swdnnDestroyTensorDescriptor(g_xDesc);
        swdnnDestroy(g_conv_handle);
        g_convDesc = g_wDesc = g_bDesc = g_yDesc = g_xDesc = NULL;
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    g_conv_swdnn_initialized = 1;
unlock:
    omp_unset_lock(&g_init_lock);
    return init_result;
}

void cleanup_conv_swdnn(void) {
    if (g_deconvDesc != NULL) {
        swdnnDestroyDeconvolutionDescriptor(g_deconvDesc);
        g_deconvDesc = NULL;
    }
    if (g_convDesc != NULL) {
        swdnnDestroyConvolutionDescriptor(g_convDesc);
        g_convDesc = NULL;
    }
    if (g_wDesc != NULL) {
        swdnnDestroyFilterDescriptor(g_wDesc);
        g_wDesc = NULL;
    }
    if (g_bDesc != NULL) {
        swdnnDestroyTensorDescriptor(g_bDesc);
        g_bDesc = NULL;
    }
    if (g_yDesc != NULL) {
        swdnnDestroyTensorDescriptor(g_yDesc);
        g_yDesc = NULL;
    }
    if (g_xDesc != NULL) {
        swdnnDestroyTensorDescriptor(g_xDesc);
        g_xDesc = NULL;
    }
    if (g_conv_handle != NULL) {
        swdnnDestroy(g_conv_handle);
        g_conv_handle = NULL;
    }
    g_conv_swdnn_initialized = 0;
}

/* ========== op_conv2d：与 c_model conv2d 对齐 ========== */
void op_conv2d(const Tensor *input, const Tensor *weight, const Tensor *bias,
               Tensor *output, int32_t stride_h, int32_t stride_w,
               int32_t pad_h, int32_t pad_w, OpContext *ctx) {
    TIMING_FUNC_START();
    
    // 关键修复：确保 swdnn 库能够充分利用从核加速
    // swdnn 库内部使用 OpenMP 进行并行化，需要设置正确的线程数
    // 优先使用环境变量 OMP_NUM_THREADS（bsub 可能会设置）
    // 如果没有设置环境变量，使用 ctx->num_threads（如果有效）
    // 否则使用默认值 64（对应 -cgsp 64 的从核数量）
    const char* omp_num_threads_env = getenv("OMP_NUM_THREADS");
    int target_threads = 64;  // 默认使用 64 个从核
    if (omp_num_threads_env != NULL) {
        int env_threads = atoi(omp_num_threads_env);
        if (env_threads > 0) {
            target_threads = env_threads;
        }
    } else if (ctx && ctx->num_threads > 0) {
        target_threads = ctx->num_threads;
    }
    // 设置 OpenMP 线程数，确保 swdnn 库能够充分利用从核
    omp_set_num_threads(target_threads);

    if (init_conv_swdnn() != 0) {
        fengwu_eprintf( "ERROR: init_conv_swdnn failed\n");
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }

    /* 与 layers.c 一致：NCHW, Stride, Dilation, 输出尺寸 */
    int N = (int)input->shape[0];
    int Ci = (int)input->shape[1];
    int Hi = (int)input->shape[2];
    int Wi = (int)input->shape[3];
    int Co = (int)weight->shape[0];
    int Kh = (int)weight->shape[2];
    int Kw = (int)weight->shape[3];
    int Ho = (Hi + pad_h * 2 - CONV_DILATION * (Kh - 1) - 1) / stride_h + 1;
    int Wo = (Wi + pad_w * 2 - CONV_DILATION * (Kw - 1) - 1) / stride_w + 1;

    ConvPara p;
    p.N = N;
    p.Ci = Ci;
    p.Hi = Hi;
    p.Wi = Wi;
    p.Co = Co;
    p.Ho = Ho;
    p.Wo = Wo;
    p.group = CONV_GROUP;
    p.Kh = Kh;
    p.Kw = Kw;

    /* 先算 workspace 大小再分配，与 c_model 的 buffer_ptr/buffer_size 用法一致 */
    int64_t col_size, gemm_size;
    get_conv_workspace_size(&p, &col_size, &gemm_size);
    int64_t total_elems = col_size + gemm_size;
    float *buffer_ptr = (float *)fengwu_malloc((size_t)total_elems * sizeof(float));
    if (!buffer_ptr) {
        fengwu_eprintf( "ERROR: conv workspace malloc failed: %lld elements\n", (long long)total_elems);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }

    int64_t im2col_malloc_size, gemm_malloc_size;
    float *im2col_malloc_ptr, *gemm_malloc_ptr;
    get_conv_block_size(&p, buffer_ptr, total_elems,
                        &im2col_malloc_size, &gemm_malloc_size,
                        &gemm_malloc_ptr, &im2col_malloc_ptr);

    /* 与 layers.c 一致的描述符：format, dataType, Group */
    swdnnTensorFormat_t format = SWDNN_TENSOR_NCHW;
    swdnnDataType_t dataType = SWDNN_DATA_FLOAT;
    float alpha = 1.0f;
    float beta = 0.0f;
    swdnnStatus_t status;

    status = swdnnSetTensor4dDescriptor(g_xDesc, format, dataType, N, Ci, Hi, Wi);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    /* 与 layers.c：wDesc 为 Co, Ci/Group, Khw, Khw，注意参数顺序是 (filterDesc, format, dataType, ...) */
    status = swdnnSetFilter4dDescriptor(g_wDesc, format, dataType, Co, Ci / CONV_GROUP, Kh, Kw);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetTensor4dDescriptor(g_bDesc, format, dataType, 1, Co, 1, 1);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetTensor4dDescriptor(g_yDesc, format, dataType, N, Co, Ho, Wo);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    /* 与 layers.c：Pad, Pad, Stride, Stride, Dilation, Dilation, mode, dataType */
    status = swdnnSetConvolution2dDescriptor(g_convDesc, pad_h, pad_w, stride_h, stride_w,
                                           CONV_DILATION, CONV_DILATION, SWDNN_CONVOLUTION, dataType);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetConvolutionGroupCount(g_convDesc, CONV_GROUP);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    if (bias) {
        status = swdnnConvolutionBiasForward_malloc(g_conv_handle, &alpha, g_xDesc, input->data,
                                                   g_wDesc, weight->data, g_bDesc, bias->data,
                                                   g_convDesc, SWDNN_CONVOLUTION_FWD_ALGO_IM2COL,
                                                   &beta, g_yDesc, output->data,
                                                   im2col_malloc_ptr, im2col_malloc_size,
                                                   gemm_malloc_ptr, gemm_malloc_size);
    } else {
        status = swdnnConvolutionForward_malloc(g_conv_handle, &alpha, g_xDesc, input->data,
                                               g_wDesc, weight->data, g_convDesc,
                                               SWDNN_CONVOLUTION_FWD_ALGO_IM2COL,
                                               &beta, g_yDesc, output->data,
                                               im2col_malloc_ptr, im2col_malloc_size,
                                               gemm_malloc_ptr, gemm_malloc_size);
    }

    fengwu_free(buffer_ptr);
    
    if (status != SWDNN_STATUS_SUCCESS) {
        memset(output->data, 0, output->size * sizeof(float));
    }
    TIMING_FUNC_END();
}

/*
 * 反卷积 workspace 分块设置，与 get_conv_block_size 对应但使用 deconv 的 col buffer 公式。
 * col_buffer_size = Co * Kh * Kw * Hi * Wi
 */
static void get_deconv_block_size(const ConvPara_t p, const float *ptr, int64_t ptr_malloc_size,
                                  int64_t *im2col_malloc_size, int64_t *gemm_malloc_size,
                                  float **gemm_malloc_ptr, float **im2col_malloc_ptr) {
    int64_t col_buffer_size = (int64_t)(p->Co / p->group) * p->Kh * p->Kw * p->Hi * p->Wi;
    int gemm_M = p->Ci;
    int gemm_N = p->Hi * p->Wi;
    int gemm_K = (p->Co / p->group) * p->Kh * p->Kw;
    int bM, bN, bK, kernel_type;
    get_blocks(gemm_M, gemm_N, gemm_K, &bM, &bN, &bK, &kernel_type);
    int Mend = ((gemm_M + bM - 1) / bM) * bM;
    int Nend = ((gemm_N + bN - 1) / bN) * bN;
    int Kend = ((gemm_K + bK - 1) / bK) * bK;
    int64_t gemm_buffer_size = 0;
    if (Mend > gemm_M || Kend > gemm_K) gemm_buffer_size += (int64_t)Mend * Kend;
    if (Nend > gemm_N || Kend > gemm_K) gemm_buffer_size += (int64_t)Nend * Kend;
    if (Mend > gemm_M || Nend > gemm_N) gemm_buffer_size += (int64_t)Mend * Nend;

    *im2col_malloc_size = col_buffer_size;
    *gemm_malloc_size = gemm_buffer_size;
    assert(ptr_malloc_size >= (col_buffer_size + gemm_buffer_size));
    *im2col_malloc_ptr = (float *)ptr;
    *gemm_malloc_ptr = (float *)ptr + col_buffer_size;
}

/* ========== op_conv_transpose2d ========== */
void op_conv_transpose2d(const Tensor *input, const Tensor *weight, const Tensor *bias,
                         Tensor *output, int32_t stride_h, int32_t stride_w,
                         int32_t pad_h, int32_t pad_w, OpContext *ctx) {
    // 关键修复：确保 swdnn 库能够充分利用从核加速
    // 设置 OpenMP 线程数以充分利用从核
    const char* omp_num_threads_env = getenv("OMP_NUM_THREADS");
    int target_threads = 64;  // 默认使用 64 个从核
    if (omp_num_threads_env != NULL) {
        int env_threads = atoi(omp_num_threads_env);
        if (env_threads > 0) {
            target_threads = env_threads;
        }
    } else if (ctx && ctx->num_threads > 0) {
        target_threads = ctx->num_threads;
    }
    omp_set_num_threads(target_threads);

    if (init_conv_swdnn() != 0) {
        fengwu_eprintf( "ERROR: init_conv_swdnn failed (deconv)\n");
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }

    int N = (int)input->shape[0];
    int Ci = (int)input->shape[1];
    int Hi = (int)input->shape[2];
    int Wi = (int)input->shape[3];
    int Co = (int)weight->shape[1]; /* 反卷积输出通道 */
    int Kh = (int)weight->shape[2];
    int Kw = (int)weight->shape[3];
    int Ho = (int)output->shape[2];
    int Wo = (int)output->shape[3];

    ConvPara p;
    p.N = N;
    p.Ci = Ci;
    p.Hi = Hi;
    p.Wi = Wi;
    p.Co = Co;
    p.Ho = Ho;
    p.Wo = Wo;
    p.group = CONV_GROUP;
    p.Kh = Kh;
    p.Kw = Kw;

    int64_t col_size, gemm_size;
    get_deconv_workspace_size(&p, &col_size, &gemm_size);
    int64_t total_elems = col_size + gemm_size;
    float *buffer_ptr = (float *)fengwu_malloc((size_t)total_elems * sizeof(float));
    if (!buffer_ptr) {
        fengwu_eprintf( "ERROR: deconv workspace malloc failed\n");
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }

    int64_t im2col_malloc_size, gemm_malloc_size;
    float *im2col_malloc_ptr, *gemm_malloc_ptr;
    get_deconv_block_size(&p, buffer_ptr, total_elems,
                        &im2col_malloc_size, &gemm_malloc_size,
                        &gemm_malloc_ptr, &im2col_malloc_ptr);

    swdnnTensorFormat_t format = SWDNN_TENSOR_NCHW;
    swdnnDataType_t dataType = SWDNN_DATA_FLOAT;
    float alpha = 1.0f;
    float beta = 0.0f;
    swdnnStatus_t status;

    status = swdnnSetTensor4dDescriptor(g_xDesc, format, dataType, N, Ci, Hi, Wi);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetFilter4dDescriptor(g_wDesc, format, dataType, (int)weight->shape[0], Co, Kh, Kw);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetTensor4dDescriptor(g_bDesc, format, dataType, 1, Co, 1, 1);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetTensor4dDescriptor(g_yDesc, format, dataType, N, Co, Ho, Wo);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetDeconvolution2dDescriptor(g_deconvDesc, pad_h, pad_w, stride_h, stride_w, 0, 0, CONV_DILATION, CONV_DILATION, SWDNN_CONVOLUTION, dataType);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }

    if (bias) {
        status = swdnnDeconvolutionBiasForward_malloc(g_conv_handle, &alpha, g_xDesc, input->data,
                                                      g_wDesc, weight->data, g_bDesc, bias->data,
                                                      g_deconvDesc, SWDNN_CONVOLUTION_FWD_ALGO_IM2COL,
                                                      &beta, g_yDesc, output->data,
                                                      im2col_malloc_ptr, im2col_malloc_size,
                                                      gemm_malloc_ptr, gemm_malloc_size);
    } else {
        status = swdnnDeconvolutionForward_malloc(g_conv_handle, &alpha, g_xDesc, input->data,
                                                  g_wDesc, weight->data, g_deconvDesc,
                                                  SWDNN_CONVOLUTION_FWD_ALGO_IM2COL,
                                                  &beta, g_yDesc, output->data,
                                                  im2col_malloc_ptr, im2col_malloc_size,
                                                  gemm_malloc_ptr, gemm_malloc_size);
    }

    fengwu_free(buffer_ptr);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_eprintf( "ERROR: swdnn deconv forward failed: %d\n", status);
    }
}

#else
#error "No conv implementation selected. Please define USE_ONEDNN or USE_SWDNN"
#endif
