#include "operators.h"
#include "timing.h"
#include "arch_config.h"
#include "fengwu_log.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(ARCH_920F)
// ===================== ARM 920F：SVE 向量化实现 =====================
#include <arm_sve.h>
#include <omp.h>

void cleanup_ln_onednn(void) { (void)0; }
void op_onednn_warmup_layernorm(void) { (void)0; }

void op_layer_norm(const Tensor* input, const Tensor* gamma, const Tensor* beta,
                   Tensor* output, float eps, OpContext* ctx) {

    TIMING_FUNC_START();

    int64_t batch_size = input->shape[0];
    int64_t spatial_size = 1;
    for (int32_t i = 1; i < input->ndim - 1; i++)
        spatial_size *= input->shape[i];

    int64_t channels = input->shape[input->ndim - 1];
    int64_t total_elements = batch_size * spatial_size;

    const float* in_data = (float*)input->data;
    const float* gamma_data = (float*)gamma->data;
    const float* beta_data = (float*)beta->data;
    float* out_data = (float*)output->data;

#pragma omp parallel for num_threads(ctx->num_threads) schedule(guided)
    for (int64_t i = 0; i < total_elements; i++) {

        const float* in_ptr = in_data + i * channels;
        float* out_ptr = out_data + i * channels;

        svfloat32_t sum_vec = svdup_f32(0.0f);
        svfloat32_t sum_sq_vec = svdup_f32(0.0f);

        int64_t c = 0;

        for (; c < channels; c += svcntw()) {

            svbool_t pg = svwhilelt_b32(c, channels);

            svfloat32_t data = svld1(pg, in_ptr + c);

            sum_vec = svadd_f32_m(pg, sum_vec, data);
            sum_sq_vec = svmla_f32_m(pg, sum_sq_vec, data, data);
        }

        float sum = svaddv(svptrue_b32(), sum_vec);
        float sum_sq = svaddv(svptrue_b32(), sum_sq_vec);

        float mean = sum / channels;
        float var = (sum_sq / channels) - mean * mean;
        float inv_std = 1.0f / sqrtf(var + eps);

        svfloat32_t mean_vec = svdup_f32(mean);
        svfloat32_t inv_std_vec = svdup_f32(inv_std);

        c = 0;

        for (; c < channels; c += svcntw()) {

            svbool_t pg = svwhilelt_b32(c, channels);

            svfloat32_t in_vec = svld1(pg, in_ptr + c);
            svfloat32_t gamma_vec = svld1(pg, gamma_data + c);
            svfloat32_t beta_vec = svld1(pg, beta_data + c);

            svfloat32_t norm = svsub_f32_m(pg, in_vec, mean_vec);
            norm = svmul_f32_m(pg, norm, inv_std_vec);

            svfloat32_t out = svmla_f32_m(pg, beta_vec, norm, gamma_vec);

            svst1(pg, out_ptr + c, out);
        }
    }

    TIMING_FUNC_END();
}

#elif defined(ARCH_X86)
// ===================== x86：Intel oneDNN LayerNorm 实现 =====================
#include <dnnl.h>
#include <omp.h>

static dnnl_engine_t g_ln_engine = NULL;
static dnnl_stream_t g_ln_stream = NULL;
static int g_ln_onednn_initialized = 0;

static int init_ln_onednn(void) {
    if (g_ln_onednn_initialized) return 0;
    dnnl_status_t status = dnnl_engine_create(&g_ln_engine, dnnl_cpu, 0);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create oneDNN engine for layernorm: %d\n", status);
        return -1;
    }
    status = dnnl_stream_create(&g_ln_stream, g_ln_engine, dnnl_stream_default_flags);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create oneDNN stream for layernorm: %d\n", status);
        dnnl_engine_destroy(g_ln_engine);
        g_ln_engine = NULL;
        return -1;
    }
    g_ln_onednn_initialized = 1;
    return 0;
}

void cleanup_ln_onednn(void) {
    if (g_ln_stream != NULL) {
        dnnl_stream_destroy(g_ln_stream);
        g_ln_stream = NULL;
    }
    if (g_ln_engine != NULL) {
        dnnl_engine_destroy(g_ln_engine);
        g_ln_engine = NULL;
    }
    g_ln_onednn_initialized = 0;
}

void op_onednn_warmup_layernorm(void) { (void)init_ln_onednn(); }

void op_layer_norm(const Tensor* input, const Tensor* gamma, const Tensor* beta,
                   Tensor* output, float eps, OpContext* ctx) {

    TIMING_FUNC_START();
    (void)ctx;

    int64_t batch_size = input->shape[0];
    int64_t spatial_size = 1;
    for (int32_t i = 1; i < input->ndim - 1; i++)
        spatial_size *= input->shape[i];
    int64_t channels = input->shape[input->ndim - 1];
    int64_t total_elements = batch_size * spatial_size;

    if (init_ln_onednn() != 0) {
        TIMING_FUNC_END();
        return;
    }

    dnnl_dims_t dims = { total_elements, channels };
    dnnl_memory_desc_t src_md = NULL, dst_md = NULL;
    dnnl_status_t status = dnnl_memory_desc_create_with_tag(&src_md, 2, dims, dnnl_f32, dnnl_ab);
    if (status != dnnl_success) {
        TIMING_FUNC_END();
        return;
    }
    status = dnnl_memory_desc_create_with_tag(&dst_md, 2, dims, dnnl_f32, dnnl_ab);
    if (status != dnnl_success) {
        dnnl_memory_desc_destroy(src_md);
        TIMING_FUNC_END();
        return;
    }

    dnnl_primitive_desc_t ln_pd = NULL;
    status = dnnl_layer_normalization_forward_primitive_desc_create(
        &ln_pd, g_ln_engine, dnnl_forward_inference,
        src_md, dst_md, NULL, eps,
        (unsigned)(dnnl_use_scale | dnnl_use_shift),
        NULL);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: dnnl_layer_normalization_forward_primitive_desc_create: %d\n", status);
        dnnl_memory_desc_destroy(dst_md);
        dnnl_memory_desc_destroy(src_md);
        TIMING_FUNC_END();
        return;
    }

    dnnl_primitive_t ln_prim = NULL;
    status = dnnl_primitive_create(&ln_prim, ln_pd);
    if (status != dnnl_success) {
        dnnl_primitive_desc_destroy(ln_pd);
        dnnl_memory_desc_destroy(dst_md);
        dnnl_memory_desc_destroy(src_md);
        TIMING_FUNC_END();
        return;
    }

    const_dnnl_memory_desc_t q_src = NULL, q_dst = NULL;
    dnnl_primitive_desc_query(ln_pd, dnnl_query_src_md, 0, &q_src);
    dnnl_primitive_desc_query(ln_pd, dnnl_query_dst_md, 0, &q_dst);

    /* oneDNN: γ 和 β 为两个独立的 1D 张量 [C]，执行参数为 DNNL_ARG_SCALE / DNNL_ARG_SHIFT */
    dnnl_dims_t c_dim = { channels };
    dnnl_memory_desc_t scale_md = NULL, shift_md = NULL;
    status = dnnl_memory_desc_create_with_tag(&scale_md, 1, c_dim, dnnl_f32, dnnl_a);
    if (status != dnnl_success) {
        dnnl_primitive_destroy(ln_prim);
        dnnl_primitive_desc_destroy(ln_pd);
        dnnl_memory_desc_destroy(dst_md);
        dnnl_memory_desc_destroy(src_md);
        TIMING_FUNC_END();
        return;
    }
    status = dnnl_memory_desc_create_with_tag(&shift_md, 1, c_dim, dnnl_f32, dnnl_a);
    if (status != dnnl_success) {
        dnnl_memory_desc_destroy(scale_md);
        dnnl_primitive_destroy(ln_prim);
        dnnl_primitive_desc_destroy(ln_pd);
        dnnl_memory_desc_destroy(dst_md);
        dnnl_memory_desc_destroy(src_md);
        TIMING_FUNC_END();
        return;
    }

    dnnl_memory_t src_mem = NULL, dst_mem = NULL, scale_mem = NULL, shift_mem = NULL;
    status = dnnl_memory_create(&src_mem, q_src, g_ln_engine, (void*)input->data);
    if (status != dnnl_success) goto cleanup_mem;
    status = dnnl_memory_create(&dst_mem, q_dst, g_ln_engine, (void*)output->data);
    if (status != dnnl_success) {
        dnnl_memory_destroy(src_mem);
        goto cleanup_mem;
    }
    status = dnnl_memory_create(&scale_mem, scale_md, g_ln_engine, (void*)gamma->data);
    if (status != dnnl_success) {
        dnnl_memory_destroy(dst_mem);
        dnnl_memory_destroy(src_mem);
        goto cleanup_mem;
    }
    status = dnnl_memory_create(&shift_mem, shift_md, g_ln_engine, (void*)beta->data);
    if (status != dnnl_success) {
        dnnl_memory_destroy(scale_mem);
        dnnl_memory_destroy(dst_mem);
        dnnl_memory_destroy(src_mem);
        goto cleanup_mem;
    }

    dnnl_exec_arg_t args[] = {
        { DNNL_ARG_SRC, src_mem },
        { DNNL_ARG_DST, dst_mem },
        { DNNL_ARG_SCALE, scale_mem },
        { DNNL_ARG_SHIFT, shift_mem },
    };
    status = dnnl_primitive_execute(ln_prim, g_ln_stream, 4, args);
    if (status != dnnl_success)
        fengwu_eprintf( "ERROR: dnnl_primitive_execute layernorm: %d\n", status);

    dnnl_stream_wait(g_ln_stream);
    dnnl_memory_destroy(shift_mem);
    dnnl_memory_destroy(scale_mem);
    dnnl_memory_destroy(dst_mem);
    dnnl_memory_destroy(src_mem);
    dnnl_memory_desc_destroy(shift_md);
    dnnl_memory_desc_destroy(scale_md);
    dnnl_primitive_destroy(ln_prim);
    dnnl_primitive_desc_destroy(ln_pd);
    dnnl_memory_desc_destroy(dst_md);
    dnnl_memory_desc_destroy(src_md);
    TIMING_FUNC_END();
    return;

cleanup_mem:
    dnnl_primitive_destroy(ln_prim);
    dnnl_primitive_desc_destroy(ln_pd);
    dnnl_memory_desc_destroy(shift_md);
    dnnl_memory_desc_destroy(scale_md);
    dnnl_memory_desc_destroy(dst_md);
    dnnl_memory_desc_destroy(src_md);
    TIMING_FUNC_END();
}

#elif defined(USE_SWDNN)
// ===================== SW平台：手动实现（swdnn没有LayerNorm API） =====================
#include <omp.h>

// LayerNorm实现 (手动实现，swdnn没有LayerNorm API)
void op_layer_norm(const Tensor* input, const Tensor* gamma, const Tensor* beta,
                   Tensor* output, float eps, OpContext* ctx) {
    TIMING_FUNC_START();
    // input: [B, H, W, C] 或 [B, L, C]
    // gamma, beta: [C]
    // output: [B, H, W, C] 或 [B, L, C]
    
    if (!input || !gamma || !beta || !output) {
        #pragma omp master
        {
            fengwu_eprintf( "ERROR: NULL pointer in op_layer_norm!\n");
            fengwu_eprintf( "  input=%p, gamma=%p, beta=%p, output=%p\n",
                    (void*)input, (void*)gamma, (void*)beta, (void*)output);
            fflush(stderr);
        }
        TIMING_FUNC_END();
        return;
    }
    
    if (!input->data || !gamma->data || !beta->data || !output->data) {
        #pragma omp master
        {
            fengwu_eprintf( "ERROR: NULL data pointer in op_layer_norm!\n");
            fengwu_eprintf( "  input->data=%p, gamma->data=%p, beta->data=%p, output->data=%p\n",
                    input->data, gamma->data, beta->data, output->data);
            fflush(stderr);
        }
        TIMING_FUNC_END();
        return;
    }
    
    // 计算维度
    int64_t batch_size = input->shape[0];
    int64_t spatial_size = 1;
    for (int32_t i = 1; i < input->ndim - 1; i++) {
        spatial_size *= input->shape[i];
    }
    int64_t channels = input->shape[input->ndim - 1];
    
    const float* in_data = (const float*)input->data;
    const float* gamma_data = (const float*)gamma->data;
    const float* beta_data = (const float*)beta->data;
    float* out_data = (float*)output->data;
    
    // 使用double精度和Kahan求和提高数值稳定性
    #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < batch_size; b++) {
        for (int64_t s = 0; s < spatial_size; s++) {
            int64_t offset = (b * spatial_size + s) * channels;
            const float* in_ptr = in_data + offset;
            float* out_ptr = out_data + offset;
            
            // 计算均值（使用Kahan求和）
            double mean = 0.0;
            double c_mean = 0.0;
            for (int64_t c = 0; c < channels; c++) {
                double y = (double)in_ptr[c] - c_mean;
                double t = mean + y;
                c_mean = (t - mean) - y;
                mean = t;
            }
            mean /= (double)channels;
            
            // 计算方差（使用Kahan求和）
            double var = 0.0;
            double c_var = 0.0;
            for (int64_t c = 0; c < channels; c++) {
                double diff = (double)in_ptr[c] - mean;
                double sq = diff * diff;
                double y = sq - c_var;
                double t = var + y;
                c_var = (t - var) - y;
                var = t;
            }
            var /= (double)channels;
            
            // 归一化并应用缩放和偏移
            double inv_std = 1.0 / sqrt(var + (double)eps);
            for (int64_t c = 0; c < channels; c++) {
                double normalized = ((double)in_ptr[c] - mean) * inv_std;
                double scaled = normalized * (double)gamma_data[c];
                out_ptr[c] = (float)(scaled + (double)beta_data[c]);
            }
        }
    }
    TIMING_FUNC_END();
}

#else
#error "No layernorm implementation selected. Define ARCH_920F (SVE), ARCH_X86 (oneDNN), or USE_SWDNN."
#endif

// ===================== 架构无关的实现（保留920F原始代码） =====================

// 融合的LayerNorm + Linear（优化版本）
void op_layernorm_linear(const Tensor* input, const Tensor* gamma, const Tensor* beta,
                         const Tensor* weight, const Tensor* bias,
                         Tensor* output, float eps, OpContext* ctx) {
    // 优化：直接在输出上进行 LayerNorm，然后原地做 Linear
    // 这样可以减少一次内存分配和拷贝
    
    int64_t B = input->shape[0];
    int64_t L = 1;
    for (int32_t i = 1; i < input->ndim - 1; i++) {
        L *= input->shape[i];
    }
    int64_t C_in = input->shape[input->ndim - 1];
    int64_t C_out = weight->shape[0];
    
    // 创建临时张量用于 LayerNorm 输出
    Tensor* norm_output = tensor_create(input->shape, input->ndim, DTYPE_FP32, ctx->numa_node);
    
    // LayerNorm
    op_layer_norm(input, gamma, beta, norm_output, eps, ctx);
    
    // Linear: 使用优化的矩阵乘法
    // weight: [C_out, C_in] (PyTorch格式) -> 需要转置
    
    // 优化：预先转置权重（如果多次调用，可以缓存转置结果）
    Tensor* weight_T = tensor_create((int64_t[]){C_in, C_out}, 2, DTYPE_FP32, ctx->numa_node);
    const float* w_src = (const float*)weight->data;
    float* w_dst = (float*)weight_T->data;
    
    // 转置: W[i, j] -> W_T[j, i]，使用分块提高 cache 命中率
    #define TRANSPOSE_TILE 32
    #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
    for (int64_t i_tile = 0; i_tile < C_out; i_tile += TRANSPOSE_TILE) {
        for (int64_t j_tile = 0; j_tile < C_in; j_tile += TRANSPOSE_TILE) {
            int64_t i_end = (i_tile + TRANSPOSE_TILE < C_out) ? i_tile + TRANSPOSE_TILE : C_out;
            int64_t j_end = (j_tile + TRANSPOSE_TILE < C_in) ? j_tile + TRANSPOSE_TILE : C_in;
            
            for (int64_t i = i_tile; i < i_end; i++) {
                for (int64_t j = j_tile; j < j_end; j++) {
                    w_dst[j * C_out + i] = w_src[i * C_in + j];
                }
            }
        }
    }
    #undef TRANSPOSE_TILE
    
    // Reshape为2D进行矩阵乘法
    int64_t matmul_shape_a[] = {B * L, C_in};
    int64_t matmul_shape_b[] = {C_in, C_out};
    int64_t matmul_shape_c[] = {B * L, C_out};
    
    Tensor temp_a = {norm_output->data, matmul_shape_a, NULL, 2, DTYPE_FP32, B * L * C_in, -1, 0};
    Tensor temp_b = {weight_T->data, matmul_shape_b, NULL, 2, DTYPE_FP32, C_in * C_out, -1, 0};
    Tensor temp_c = {output->data, matmul_shape_c, NULL, 2, DTYPE_FP32, B * L * C_out, -1, 0};
    
    op_matmul(&temp_a, &temp_b, &temp_c, ctx);
    
    tensor_destroy(weight_T);
    
    // 加bias（优化：循环展开）
    if (bias) {
        const float* bias_data = (const float*)bias->data;
        float* out_data = (float*)output->data;
        
        #pragma omp parallel for num_threads(ctx->num_threads)
        for (int64_t i = 0; i < B * L; i++) {
            // 循环展开（4路）
            int64_t c = 0;
            for (; c + 3 < C_out; c += 4) {
                out_data[i * C_out + c] = (float)((double)out_data[i * C_out + c] + (double)bias_data[c]);
                out_data[i * C_out + c + 1] = (float)((double)out_data[i * C_out + c + 1] + (double)bias_data[c + 1]);
                out_data[i * C_out + c + 2] = (float)((double)out_data[i * C_out + c + 2] + (double)bias_data[c + 2]);
                out_data[i * C_out + c + 3] = (float)((double)out_data[i * C_out + c + 3] + (double)bias_data[c + 3]);
            }
            // 处理剩余元素
            for (; c < C_out; c++) {
                out_data[i * C_out + c] = (float)((double)out_data[i * C_out + c] + (double)bias_data[c]);
            }
        }
    }
    
    tensor_destroy(norm_output);
}
