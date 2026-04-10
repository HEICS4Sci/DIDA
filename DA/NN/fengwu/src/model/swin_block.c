#include "model.h"
#include "timing.h"
#include "arch_config.h"
#include "fengwu_mem.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <stdbool.h>
#include <math.h>
#include <omp.h>
#include "fengwu_log.h"

// ==================== MLP FP16 shgemm 支持 ====================
#if defined(USE_FP16_GEMM) && (defined(ARCH_920F) || defined(ARCH_X86))
#include <stdint.h>
extern void cblas_shgemm(const int order, const int transA, const int transB,
                         const int M, const int N, const int K,
                         const float alpha, const void* A, const int lda,
                         const void* B, const int ldb,
                         const float beta, float* C, const int ldc);
#define MLP_USE_SHGEMM 1
#define MLP_SGEMM_PARALLEL_THRESHOLD 1000000LL
#else
#define MLP_USE_SHGEMM 0
#endif

// ===================== FP16 激活值存储辅助宏 =====================
// 在 USE_FP16_GEMM 模式下，中间激活 tensor 用 FP16 存储以节省约 50% 内存。
// 算子本身仍以 FP32 计算，在调用前后做 FP16↔FP32 转换。
//
// 使用方式：
//   ACT_ALLOC(t, shape, ndim, ctx)   — 分配激活 tensor（FP16 或 FP32）
//   ACT_TO_FP32(fp32_t, fp16_t)      — 将 FP16 激活解压为 FP32（供算子使用）
//   ACT_FROM_FP32(fp16_t, fp32_t)    — 将算子 FP32 输出压缩回 FP16
//   ACT_GET_FP32(fp32_t, fp16_t)     — 若 fp16_t 非 NULL 则解压，否则直接用 fp16_t（实为 FP32）
//   ACT_FREE_FP32(fp32_t, fp16_t)    — 若 fp16_t 非 NULL 则释放临时 FP32，否则不操作

#if defined(USE_FP16_GEMM)
#define ACT_DTYPE DTYPE_FP16

// 分配 FP16 激活 tensor
#define ACT_ALLOC(t, shape_arr, ndim_val, ctx_ptr) \
    do { \
        int64_t _byte = 1; \
        for (int _i = 0; _i < (ndim_val); _i++) _byte *= (shape_arr)[_i]; \
        void* _data = (ctx_ptr)->use_hbm ? \
            fengwu_malloc_hbm(_byte * sizeof(fp16_t)) : \
            fengwu_malloc(_byte * sizeof(fp16_t)); \
        (t) = tensor_create_view((shape_arr), (ndim_val), DTYPE_FP16, _data); \
        if ((t)) { (t)->owns_data = 1; } \
    } while(0)

// 将 FP16 激活解压为临时 FP32 tensor（供算子使用）
#define ACT_TO_FP32(fp32_t, fp16_t) \
    ((fp16_t) ? tensor_expand_fp16_to_fp32((fp16_t), (fp16_t)->use_hbm) : NULL)

// 将算子 FP32 输出压缩回已分配的 FP16 tensor，并释放临时 FP32
#define ACT_FROM_FP32(fp16_t, fp32_t) \
    do { \
        if ((fp16_t) && (fp32_t)) { \
            tensor_compress_fp32_to_fp16((fp16_t), (fp32_t)); \
            tensor_destroy(fp32_t); \
            (fp32_t) = NULL; \
        } \
    } while(0)

// 获取 FP32 视图：若 fp16_t 非 NULL 则解压，否则直接返回 fp16_t（此时它本身就是 FP32）
#define ACT_GET_FP32(fp32_t, fp16_t) \
    ((fp32_t) = ACT_TO_FP32(fp32_t, fp16_t))

// 释放临时 FP32（仅当 fp16_t 非 NULL 时才有临时 FP32 需要释放）
#define ACT_FREE_FP32(fp32_t, fp16_t) \
    do { if ((fp16_t) && (fp32_t)) { tensor_destroy(fp32_t); (fp32_t) = NULL; } } while(0)

// FP16 模式下 fp16_t 就是激活存储，fp32_t 是临时解压
typedef uint16_t fp16_t;

#else  // !USE_FP16_GEMM — 普通 FP32 路径，宏退化为无操作

#define ACT_DTYPE DTYPE_FP32

#define ACT_ALLOC(t, shape_arr, ndim_val, ctx_ptr) \
    (t) = tensor_create_hbm((shape_arr), (ndim_val), DTYPE_FP32, (ctx_ptr)->numa_node)

#define ACT_TO_FP32(fp32_t, fp16_t)    (fp16_t)
#define ACT_FROM_FP32(fp16_t, fp32_t)  do { (void)(fp16_t); (void)(fp32_t); } while(0)
#define ACT_GET_FP32(fp32_t, fp16_t)   ((fp32_t) = (fp16_t))
#define ACT_FREE_FP32(fp32_t, fp16_t)  do { (void)(fp32_t); (void)(fp16_t); } while(0)

#endif  // USE_FP16_GEMM

// Swin Transformer Block前向传播
void swin_block_forward(const WindowAttnBlock* block, const Tensor* input, Tensor* output, OpContext* ctx) {
    TIMING_FUNC_START();
    // input/output: [B, H, W, C]
    if (!block->norm1_gamma || !block->norm1_beta) {
        fengwu_eprintf( "ERROR: norm1_gamma or norm1_beta is NULL!\n");
        fflush(stderr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    // USE_FP16_GEMM 模式下 qkv_weight/proj_weight FP32 已被释放，检查 FP16 版本
#if defined(USE_FP16_GEMM)
    if (!block->qkv_weight_fp16 || !block->qkv_bias || !block->proj_weight_fp16 || !block->proj_bias) {
        fengwu_eprintf( "ERROR: qkv_weight_fp16, qkv_bias, proj_weight_fp16, or proj_bias is NULL!\n");
        fengwu_eprintf( "  qkv_weight_fp16: %p, qkv_bias: %p, proj_weight_fp16: %p, proj_bias: %p\n",
                block->qkv_weight_fp16, (void*)block->qkv_bias,
                block->proj_weight_fp16, (void*)block->proj_bias);
        fflush(stderr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
#else
    if (!block->qkv_weight || !block->qkv_bias || !block->proj_weight || !block->proj_bias) {
        fengwu_eprintf( "ERROR: qkv_weight, qkv_bias, proj_weight, or proj_bias is NULL!\n");
        fengwu_eprintf( "  qkv_weight: %p, qkv_bias: %p, proj_weight: %p, proj_bias: %p\n",
                (void*)block->qkv_weight, (void*)block->qkv_bias,
                (void*)block->proj_weight, (void*)block->proj_bias);
        fflush(stderr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
#endif
    
    // ---- 1. LayerNorm1 ----
    // norm1 输出直接保持 FP32，用完即释放，不做 FP16 压缩（生命周期极短，压缩无收益）
    Tensor* norm1_out = tensor_create_hbm(input->shape, input->ndim, DTYPE_FP32, ctx->numa_node);
    TIMING_START("swin_block_forward::op_layer_norm1");
    op_layer_norm(input, block->norm1_gamma, block->norm1_beta, norm1_out, 1e-6f, ctx);
    TIMING_END("swin_block_forward::op_layer_norm1");

    // ---- 2. Window Attention ----
    // attn 输出直接保持 FP32，用完即释放
    Tensor* attn_out = tensor_create_hbm(input->shape, input->ndim, DTYPE_FP32, ctx->numa_node);

    WindowAttnConfig attn_config_with_bias = block->attn_config;
    attn_config_with_bias.relative_position_bias_table = block->relative_position_bias_table;
    attn_config_with_bias.relative_position_index = block->relative_position_index;
    attn_config_with_bias.attn_mask = block->attn_mask;
    attn_config_with_bias.qkv_weight_fp16 = block->qkv_weight_fp16;
    attn_config_with_bias.proj_weight_fp16 = block->proj_weight_fp16;

    if (!attn_config_with_bias.use_rope) {
        if (!block->relative_position_bias_table) {
            fengwu_eprintf( "WARNING: relative_position_bias_table is NULL in swin_block_forward (Swin mode)\n");
            fflush(stderr);
        }
        if (!block->relative_position_index) {
            fengwu_eprintf( "WARNING: relative_position_index is NULL in swin_block_forward (Swin mode)\n");
            fflush(stderr);
        }
        if (block->relative_position_bias_table && !block->relative_position_bias_table->data) {
            fengwu_eprintf( "ERROR: relative_position_bias_table->data is NULL!\n");
            fflush(stderr);
            memset(output->data, 0, output->size * sizeof(float));
            tensor_destroy(norm1_out);
            tensor_destroy(attn_out);
            return;
        }
        if (block->relative_position_index && !block->relative_position_index->data) {
            fengwu_eprintf( "ERROR: relative_position_index->data is NULL!\n");
            fflush(stderr);
            memset(output->data, 0, output->size * sizeof(float));
            tensor_destroy(norm1_out);
            tensor_destroy(attn_out);
            return;
        }
    }

    TIMING_START("swin_block_forward::op_window_attention");
    op_window_attention(norm1_out, block->qkv_weight, block->qkv_bias,
                       block->proj_weight, block->proj_bias,
                       attn_out, &attn_config_with_bias, ctx, &norm1_out);
    TIMING_END("swin_block_forward::op_window_attention");

    // 有 padding 时 norm1_out 已在 op_window_attention 内部提前释放
    // 无 padding 时在此兜底释放
    if (norm1_out) {
        tensor_destroy(norm1_out);
        norm1_out = NULL;
    }

    // ---- 3. Residual connection: residual1 = attn_out + input ----
    // residual1 生命周期跨越整个 MLP（从这里到 residual2），值得 FP16 压缩存储
    TIMING_START("swin_block_forward::residual1");
    const float* input_data = (const float*)input->data;
    float* attn_data = (float*)attn_out->data;
    #pragma omp parallel for simd num_threads(ctx->num_threads)
    for (int64_t i = 0; i < (int64_t)input->size; i++) {
        attn_data[i] += input_data[i];
    }
    TIMING_END("swin_block_forward::residual1");

#if defined(USE_FP16_GEMM)
    // 将 residual1 压缩为 FP16 存储，释放 FP32 版本
    Tensor* residual1_fp16 = tensor_create_fp16_from_fp32(attn_out, ctx->use_hbm);
    tensor_destroy(attn_out);
    attn_out = NULL;
#else
    Tensor* residual1 = attn_out;
    attn_out = NULL;
#endif

    // ---- 4. LayerNorm2 ----
    if (!block->norm2_gamma || !block->norm2_beta) {
        fengwu_eprintf( "ERROR: norm2_gamma or norm2_beta is NULL!\n");
        fflush(stderr);
        memset(output->data, 0, output->size * sizeof(float));
#if defined(USE_FP16_GEMM)
        tensor_destroy(residual1_fp16);
#else
        tensor_destroy(residual1);
#endif
        return;
    }

    // 解压 residual1 供 LayerNorm2 读取（FP32 模式下直接用）
#if defined(USE_FP16_GEMM)
    Tensor* residual1_fp32 = tensor_expand_fp16_to_fp32(residual1_fp16, ctx->use_hbm);
#else
    Tensor* residual1_fp32 = residual1;
#endif

    // norm2 输出直接保持 FP32，用完即释放
    Tensor* norm2_out = tensor_create_hbm(input->shape, input->ndim, DTYPE_FP32, ctx->numa_node);
    TIMING_START("swin_block_forward::op_layer_norm2");
    op_layer_norm(residual1_fp32, block->norm2_gamma, block->norm2_beta, norm2_out, 1e-6f, ctx);
    TIMING_END("swin_block_forward::op_layer_norm2");

    // ---- 5. MLP ----
    TIMING_START("swin_block_forward::mlp_forward");
    mlp_forward(&block->mlp, norm2_out, output, ctx);
    TIMING_END("swin_block_forward::mlp_forward");

    tensor_destroy(norm2_out);
    norm2_out = NULL;

    // ---- 6. Residual connection: output += residual1 ----
    TIMING_START("swin_block_forward::residual2");
    float* output_data = (float*)output->data;
    const float* res1_data = (const float*)residual1_fp32->data;
    #pragma omp parallel for simd num_threads(ctx->num_threads)
    for (int64_t i = 0; i < (int64_t)output->size; i++) {
        output_data[i] += res1_data[i];
    }
#if defined(USE_FP16_GEMM)
    tensor_destroy(residual1_fp32);
    residual1_fp32 = NULL;
    tensor_destroy(residual1_fp16);
    residual1_fp16 = NULL;
#else
    tensor_destroy(residual1);
    residual1 = NULL;
#endif
    TIMING_END("swin_block_forward::residual2");

    TIMING_FUNC_END();
}

// MLP前向传播
void mlp_forward(const MLP* mlp, const Tensor* input, Tensor* output, OpContext* ctx) {
    TIMING_FUNC_START();
    // input: [B, H, W, C] 或 [B, L, C]
    // fc1: C -> hidden_features
    // GELU
    // fc2: hidden_features -> C
    
    if ((!mlp->fc1_weight && !mlp->fc1_weight_T && !mlp->fc1_weight_T_fp16) || !mlp->fc1_bias ||
        (!mlp->fc2_weight && !mlp->fc2_weight_T && !mlp->fc2_weight_T_fp16) || !mlp->fc2_bias) {
        fengwu_eprintf( "ERROR: MLP weights are NULL!\n");
        fflush(stderr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    int64_t batch_size = input->shape[0];
    int64_t spatial_size = 1;
    for (int32_t i = 1; i < input->ndim - 1; i++) {
        spatial_size *= input->shape[i];
    }
    int64_t in_features = input->shape[input->ndim - 1];
    int64_t hidden_features = mlp->hidden_features;
    
    // fc1 + GELU (融合)
    int64_t hidden_shape[4];
    memcpy(hidden_shape, input->shape, input->ndim * sizeof(int64_t));
    hidden_shape[input->ndim - 1] = hidden_features;
    
    Tensor* hidden = tensor_create_hbm(hidden_shape, input->ndim, DTYPE_FP32, ctx->numa_node);

#if MLP_USE_SHGEMM
    // ==================== FC1: FP16 shgemm 路径 ====================
    if (mlp->fc1_weight_T_fp16) {
        TIMING_START("mlp_forward::fc1_shgemm");
        int64_t M = batch_size * spatial_size;
        int64_t K = in_features;
        int64_t N = hidden_features;
        
        // 将激活转为 FP16
        void* input_fp16 = alloc_and_convert_fp32_to_fp16((const float*)input->data, M * K, ctx->use_hbm);
        if (!input_fp16) {
            fengwu_eprintf("ERROR: Failed to allocate FP16 buffer for MLP fc1 input\n");
            goto fc1_fp32_fallback;
        }
        
        float* fc1_out_data = (float*)hidden->data;
        int M_i = (int)M, N_i = (int)N, K_i = (int)K;
        float alpha = 1.0f, beta = 0.0f;
        
        // cblas_shgemm: 行主序 hidden[M,N] = input_fp16[M,K] * fc1_weight_T_fp16[K,N]
        // fc1_weight_T 是 [in_features, hidden_features] = [K, N]，不需要转置
        int64_t mnk = M * N * K;
        if (mnk > MLP_SGEMM_PARALLEL_THRESHOLD) {
            int max_th = omp_get_max_threads();
            if (max_th <= 0) max_th = 8;

            // 高瘦矩阵：M 很小但 N 很大时，沿 N（列）维度分块
            // 行主序 C[M,N] = A[M,K] * B[K,N]
            // 沿 N 分块: 每个线程计算 C[:,col_start:col_start+my_cols]
            if (M_i < 1000 && N_i >= max_th * 4) {
                #pragma omp parallel num_threads(max_th)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int cols_per_thread = N_i / nthreads;
                    int remainder = N_i % nthreads;
                    int my_start = tid * cols_per_thread + (tid < remainder ? tid : remainder);
                    int my_cols = cols_per_thread + (tid < remainder ? 1 : 0);
                    
                    if (my_cols > 0) {
                        // B 列偏移: B_chunk 指向 B[:,my_start]，ldb 仍为 N_i
                        const void* b_chunk = (const char*)mlp->fc1_weight_T_fp16 + (int64_t)my_start * sizeof(uint16_t);
                        float* c_chunk = fc1_out_data + my_start;
                        cblas_shgemm(101, 111, 111,
                                     M_i, my_cols, K_i,
                                     alpha, input_fp16, K_i,
                                     b_chunk, N_i,
                                     beta, c_chunk, N_i);
                    }
                }
            } else {
                // 默认：沿 M（行）维度分块
                #pragma omp parallel num_threads(max_th)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int rows_per_thread = M_i / nthreads;
                    int remainder = M_i % nthreads;
                    int my_start = tid * rows_per_thread + (tid < remainder ? tid : remainder);
                    int my_rows = rows_per_thread + (tid < remainder ? 1 : 0);
                    
                    if (my_rows > 0) {
                        const void* a_chunk = (const char*)input_fp16 + (int64_t)my_start * K_i * sizeof(uint16_t);
                        float* c_chunk = fc1_out_data + (int64_t)my_start * N_i;
                        cblas_shgemm(101, 111, 111,
                                     my_rows, N_i, K_i,
                                     alpha, a_chunk, K_i,
                                     mlp->fc1_weight_T_fp16, N_i,
                                     beta, c_chunk, N_i);
                    }
                }
            }
        } else {
            cblas_shgemm(101, 111, 111,
                         M_i, N_i, K_i,
                         alpha, input_fp16, K_i,
                         mlp->fc1_weight_T_fp16, N_i,
                         beta, fc1_out_data, N_i);
        }
        
        free_fp16_buffer(input_fp16);
        
        // 加 bias
        const float* fc1_bias_data = (const float*)mlp->fc1_bias->data;
        float* bias_dst = (float*)hidden->data;
        #pragma omp parallel for num_threads(ctx->num_threads)
        for (int64_t i = 0; i < M; i++) {
            for (int64_t c = 0; c < N; c++) {
                bias_dst[i * N + c] += fc1_bias_data[c];
            }
        }
        
        // 调用 GELU 算子
        op_gelu(hidden, hidden, ctx);
        TIMING_END("mlp_forward::fc1_shgemm");
    } else {
fc1_fp32_fallback:
#endif
        // ==================== FC1: 原始 FP32 路径 ====================
        TIMING_START("mlp_forward::op_linear_gelu");
        op_linear_gelu(input, mlp->fc1_weight, mlp->fc1_bias, mlp->fc1_weight_T, hidden, ctx);
        TIMING_END("mlp_forward::op_linear_gelu");
#if MLP_USE_SHGEMM
    }
#endif

    Tensor* hidden_for_fc2 = hidden;

#if MLP_USE_SHGEMM
    // ==================== FC2: FP16 shgemm 路径 ====================
    if (mlp->fc2_weight_T_fp16) {
        TIMING_START("mlp_forward::fc2_shgemm");
        int64_t M = batch_size * spatial_size;
        int64_t K = hidden_features;
        int64_t N = in_features;
        
        // 将 fc1 输出（hidden）转为 FP16
        void* hidden_fp16 = alloc_and_convert_fp32_to_fp16((const float*)hidden_for_fc2->data, M * K, ctx->use_hbm);
        if (!hidden_fp16) {
            fengwu_eprintf("ERROR: Failed to allocate FP16 buffer for MLP fc2 input\n");
            goto fc2_fp32_fallback;
        }
        
        float* out_data = (float*)output->data;
        int M_i = (int)M, N_i = (int)N, K_i = (int)K;
        float alpha = 1.0f, beta = 0.0f;
        
        // cblas_shgemm: 行主序 output[M,N] = hidden_fp16[M,K] * fc2_weight_T_fp16[K,N]
        // fc2_weight_T 是 [hidden_features, in_features] = [K, N]，不需要转置
        int64_t mnk = M * N * K;
        if (mnk > MLP_SGEMM_PARALLEL_THRESHOLD) {
            int max_th = omp_get_max_threads();
            if (max_th <= 0) max_th = 8;

            // 高瘦矩阵：M 很小但 N 很大时，沿 N（列）维度分块
            if (M_i < 1000 && N_i >= max_th * 4) {
                #pragma omp parallel num_threads(max_th)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int cols_per_thread = N_i / nthreads;
                    int remainder = N_i % nthreads;
                    int my_start = tid * cols_per_thread + (tid < remainder ? tid : remainder);
                    int my_cols = cols_per_thread + (tid < remainder ? 1 : 0);
                    
                    if (my_cols > 0) {
                        const void* b_chunk = (const char*)mlp->fc2_weight_T_fp16 + (int64_t)my_start * sizeof(uint16_t);
                        float* c_chunk = out_data + my_start;
                        cblas_shgemm(101, 111, 111,
                                     M_i, my_cols, K_i,
                                     alpha, hidden_fp16, K_i,
                                     b_chunk, N_i,
                                     beta, c_chunk, N_i);
                    }
                }
            } else {
                // 默认：沿 M（行）维度分块
                #pragma omp parallel num_threads(max_th)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int rows_per_thread = M_i / nthreads;
                    int remainder = M_i % nthreads;
                    int my_start = tid * rows_per_thread + (tid < remainder ? tid : remainder);
                    int my_rows = rows_per_thread + (tid < remainder ? 1 : 0);
                    
                    if (my_rows > 0) {
                        const void* a_chunk = (const char*)hidden_fp16 + (int64_t)my_start * K_i * sizeof(uint16_t);
                        float* c_chunk = out_data + (int64_t)my_start * N_i;
                        cblas_shgemm(101, 111, 111,
                                     my_rows, N_i, K_i,
                                     alpha, a_chunk, K_i,
                                     mlp->fc2_weight_T_fp16, N_i,
                                     beta, c_chunk, N_i);
                    }
                }
            }
        } else {
            cblas_shgemm(101, 111, 111,
                         M_i, N_i, K_i,
                         alpha, hidden_fp16, K_i,
                         mlp->fc2_weight_T_fp16, N_i,
                         beta, out_data, N_i);
        }
        
        free_fp16_buffer(hidden_fp16);
        
        // 加 fc2 bias
        const float* bias_data = (const float*)mlp->fc2_bias->data;
        #pragma omp parallel for num_threads(ctx->num_threads)
        for (int64_t i = 0; i < M; i++) {
            for (int64_t c = 0; c < N; c++) {
                out_data[i * N + c] += bias_data[c];
            }
        }
        TIMING_END("mlp_forward::fc2_shgemm");
    } else {
fc2_fp32_fallback:
#endif
    // ==================== FC2: 原始 FP32 路径 ====================
    {
    int64_t matmul_shape_a[] = {batch_size * spatial_size, hidden_features};
    int64_t matmul_shape_b[] = {hidden_features, in_features};
    int64_t matmul_shape_c[] = {batch_size * spatial_size, in_features};
    
    Tensor* fc2_w_tensor = mlp->fc2_weight_T ? mlp->fc2_weight_T : NULL;
    Tensor* fc2_weight_T_fallback = NULL;
    
    if (!fc2_w_tensor) {
        fc2_weight_T_fallback = tensor_create((int64_t[]){hidden_features, in_features}, 2, DTYPE_FP32, ctx->numa_node);
        const float* fc2_w_src = (const float*)mlp->fc2_weight->data;
        float* fc2_w_dst = (float*)fc2_weight_T_fallback->data;
        
        #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
        for (int64_t i = 0; i < in_features; i++) {
            for (int64_t j = 0; j < hidden_features; j++) {
                fc2_w_dst[j * in_features + i] = fc2_w_src[i * hidden_features + j];
            }
        }
        fc2_w_tensor = fc2_weight_T_fallback;
    }
    
    Tensor temp_a = {hidden_for_fc2->data, matmul_shape_a, NULL, 2, DTYPE_FP32, batch_size * spatial_size * hidden_features, -1, 0};
    Tensor temp_b = {fc2_w_tensor->data, matmul_shape_b, NULL, 2, DTYPE_FP32, hidden_features * in_features, -1, 0};
    Tensor temp_c = {output->data, matmul_shape_c, NULL, 2, DTYPE_FP32, batch_size * spatial_size * in_features, -1, 0};
    
    TIMING_START("mlp_forward::op_matmul");
    op_matmul(&temp_a, &temp_b, &temp_c, ctx);
    TIMING_END("mlp_forward::op_matmul");
    
    if (fc2_weight_T_fallback) {
        tensor_destroy(fc2_weight_T_fallback);
    }
    
    // 加bias
    const float* bias_data = (const float*)mlp->fc2_bias->data;
    float* out_data = (float*)output->data;
    
    #pragma omp parallel for num_threads(ctx->num_threads)
    for (int64_t i = 0; i < batch_size * spatial_size; i++) {
        for (int64_t c = 0; c < in_features; c++) {
            out_data[i * in_features + c] += bias_data[c];
        }
    }
    }
#if MLP_USE_SHGEMM
    }
#endif
    
    tensor_destroy(hidden_for_fc2);
    hidden_for_fc2 = NULL;
    TIMING_FUNC_END();
}

// Patch Embedding前向传播
void patch_embed_forward(const PatchEmbed* layer, const Tensor* input, Tensor* output, OpContext* ctx) {
    TIMING_FUNC_START();
    // input: [B, C_in, H, W]
    // output: [B, L, C_out] where L = (H/stride) * (W/stride) - 修复：输出格式改为[B,L,C]与Python一致
    
    // 检查输入张量有效性
    if (!input || !output || !input->data || !output->data) {
        fengwu_eprintf( "ERROR: Invalid input/output tensors!\n");
        return;
    }
    
    // 检查权重是否已加载
    if (!layer->weight) {
        fengwu_eprintf( "ERROR: patch_embed weight is NULL!\n");
        fflush(stderr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    // 使用Conv2d
    int64_t B = input->shape[0];
    int64_t H_out = input->shape[2] / layer->stride[0];
    int64_t W_out = input->shape[3] / layer->stride[1];
    int64_t C_out = layer->embed_dim;
    int64_t L = H_out * W_out;
    
    // Conv2d输出: [B, C_out, H_out, W_out]
    int64_t conv_out_shape[] = {B, C_out, H_out, W_out};
    Tensor* conv_out = tensor_create_hbm(conv_out_shape, 4, DTYPE_FP32, ctx->numa_node);
    
    if (!conv_out) {
        fengwu_eprintf( "ERROR: Failed to create conv_out tensor!\n");
        return;
    }
    
    TIMING_START("patch_embed_forward::op_conv2d");
    op_conv2d(input, layer->weight, layer->bias, conv_out, 
              layer->stride[0], layer->stride[1], 0, 0, ctx);
    TIMING_END("patch_embed_forward::op_conv2d");
    
    const float* conv_data = (const float*)conv_out->data;
    if (!conv_data) {
        fengwu_eprintf( "ERROR: conv_out data pointer is NULL!\n");
        tensor_destroy(conv_out);
        return;
    }
    
    float* out_data = (float*)output->data;
    if (!out_data) {
        fengwu_eprintf( "ERROR: output data pointer is NULL!\n");
        tensor_destroy(conv_out);
        return;
    }
    
    // Flatten和transpose: [B, C_out, H_out, W_out] -> [B, L, C_out]
    #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t l = 0; l < L; l++) {
            int64_t h = l / W_out;
            int64_t w = l % W_out;
            for (int64_t c = 0; c < C_out; c++) {
                // src: [B, C, H, W] format
                int64_t src_idx = ((b * C_out + c) * H_out + h) * W_out + w;
                // dst: [B, L, C] format
                int64_t dst_idx = (b * L + l) * C_out + c;
                out_data[dst_idx] = conv_data[src_idx];
            }
        }
    }
    
    tensor_destroy(conv_out);
    TIMING_FUNC_END();
}

// Patch Merging前向传播
void patch_merging_forward(const PatchMerging* layer, const Tensor* input, Tensor* output, OpContext* ctx) {
    TIMING_FUNC_START();
    // input: [B, H, W, C]
    // output: [B, H/2, W/2, 2*C]
    
    int64_t B = input->shape[0];
    int64_t H = input->shape[1];
    int64_t W = input->shape[2];
    int64_t C = input->shape[3];
    
    const float* in_data = (const float*)input->data;
    
    // 分割成4个部分并拼接
    int64_t concat_shape[] = {B, H/2, W/2, 4*C};
    Tensor* concat = tensor_create_hbm(concat_shape, 4, DTYPE_FP32, ctx->numa_node);
    float* concat_data = (float*)concat->data;
    
    #pragma omp parallel for collapse(3) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t h = 0; h < H/2; h++) {
            for (int64_t w = 0; w < W/2; w++) {
                int64_t out_idx = ((b * (H/2) + h) * (W/2) + w) * 4 * C;
                
                // x0: [0::2, 0::2]
                int64_t idx0 = ((b * H + 2*h) * W + 2*w) * C;
                memcpy(&concat_data[out_idx], &in_data[idx0], C * sizeof(float));
                
                // x1: [1::2, 0::2]
                int64_t idx1 = ((b * H + 2*h+1) * W + 2*w) * C;
                memcpy(&concat_data[out_idx + C], &in_data[idx1], C * sizeof(float));
                
                // x2: [0::2, 1::2]
                int64_t idx2 = ((b * H + 2*h) * W + 2*w+1) * C;
                memcpy(&concat_data[out_idx + 2*C], &in_data[idx2], C * sizeof(float));
                
                // x3: [1::2, 1::2]
                int64_t idx3 = ((b * H + 2*h+1) * W + 2*w+1) * C;
                memcpy(&concat_data[out_idx + 3*C], &in_data[idx3], C * sizeof(float));
            }
        }
    }
    
    // LayerNorm (in-place: SVE kernel 支持 src == dst)
    TIMING_START("patch_merging_forward::op_layer_norm");
    op_layer_norm(concat, layer->norm_gamma, layer->norm_beta, concat, 1e-6f, ctx);
    TIMING_END("patch_merging_forward::op_layer_norm");
    
    if (!layer->reduction_weight_T || !layer->reduction_weight_T->data) {
        fengwu_eprintf( "ERROR: reduction_weight_T is NULL in patch_merging_forward!\n");
        fflush(stderr);
        // 填充输出为零
        memset(output->data, 0, output->size * sizeof(float));
        tensor_destroy(concat);
        return;
    }
    
    // Linear reduction: 4*C -> 2*C
    // PyTorch Linear: output = input @ weight.T
    // weight_T 已预转置: [4*C, 2*C]
    // input shape: [BL, 4*C]
    // 计算: [BL, 4*C] @ [4*C, 2*C] = [BL, 2*C]
    int64_t BL = B * (H/2) * (W/2);
    int64_t out_C = 2 * C;
    int64_t in_C = 4 * C;
    
    // Matmul: [BL, 4*C] @ [4*C, 2*C] = [BL, 2*C]
    int64_t matmul_shape_a[] = {BL, in_C};
    int64_t matmul_shape_b[] = {in_C, out_C};
    int64_t matmul_shape_c[] = {BL, out_C};
    
    Tensor temp_a = {concat->data, matmul_shape_a, NULL, 2, DTYPE_FP32, BL * in_C, -1, 0};
    Tensor temp_b = {layer->reduction_weight_T->data, matmul_shape_b, NULL, 2, DTYPE_FP32, in_C * out_C, -1, 0};
    Tensor temp_c = {output->data, matmul_shape_c, NULL, 2, DTYPE_FP32, BL * out_C, -1, 0};
    
    TIMING_START("patch_merging_forward::op_matmul");
    op_matmul(&temp_a, &temp_b, &temp_c, ctx);
    TIMING_END("patch_merging_forward::op_matmul");
    
    tensor_destroy(concat);
    TIMING_FUNC_END();
}

// Patch Expand前向传播
void patch_expand_forward(const PatchExpand* layer, const Tensor* input, Tensor* output, OpContext* ctx) {
    TIMING_FUNC_START();
    // input: [B, H, W, C]
    // output: [B, 2*H, 2*W, C/2]
    
    int64_t B = input->shape[0];
    int64_t H = input->shape[1];
    int64_t W = input->shape[2];
    int64_t C = input->shape[3];
    
    // Linear expand: C -> 2*C
    int64_t BL = B * H * W;
    int64_t expand_shape[] = {B, H, W, 2*C};
    Tensor* expanded = tensor_create_hbm(expand_shape, 4, DTYPE_FP32, ctx->numa_node);
    
    int64_t matmul_shape_a[] = {BL, C};
    int64_t matmul_shape_b[] = {C, 2*C};
    int64_t matmul_shape_c[] = {BL, 2*C};
    
    Tensor temp_a = {(void*)input->data, matmul_shape_a, NULL, 2, DTYPE_FP32, BL * C, -1, 0};
    Tensor temp_b = {(void*)layer->expand_weight->data, matmul_shape_b, NULL, 2, DTYPE_FP32, C * 2 * C, -1, 0};
    Tensor temp_c = {expanded->data, matmul_shape_c, NULL, 2, DTYPE_FP32, BL * 2 * C, -1, 0};
    
    TIMING_START("patch_expand_forward::op_matmul");
    op_matmul(&temp_a, &temp_b, &temp_c, ctx);
    TIMING_END("patch_expand_forward::op_matmul");
    
    // Rearrange: [B, H, W, 2*C] -> [B, 2*H, 2*W, C/2]
    // 将2*C拆分为 (2, 2, C/2)，然后重排
    const float* exp_data = (const float*)expanded->data;
    float* out_data = (float*)output->data;
    int64_t half_C = C / 2;
    size_t copy_bytes = (size_t)half_C * sizeof(float);
    
    #pragma omp parallel for collapse(3) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t h = 0; h < H; h++) {
            for (int64_t w = 0; w < W; w++) {
                for (int64_t p1 = 0; p1 < 2; p1++) {
                    for (int64_t p2 = 0; p2 < 2; p2++) {
                        int64_t src_base = ((b * H + h) * W + w) * 2 * C +
                                           (p1 * 2 + p2) * half_C;
                        int64_t dst_base = ((b * (2*H) + h*2+p1) * (2*W) + w*2+p2) * half_C;
                        memcpy(out_data + dst_base, exp_data + src_base, copy_bytes);
                    }
                }
            }
        }
    }
    
    // LayerNorm (in-place: SVE kernel 支持 src == dst)
    TIMING_START("patch_expand_forward::op_layer_norm");
    op_layer_norm(output, layer->norm_gamma, layer->norm_beta, output, 1e-6f, ctx);
    TIMING_END("patch_expand_forward::op_layer_norm");
    
    tensor_destroy(expanded);
    TIMING_FUNC_END();
}
