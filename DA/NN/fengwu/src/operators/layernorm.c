#include "operators.h"
#include "arch_config.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(USE_ONEDNN)
// ===================== 920F平台：oneDNN实现 =====================
#include <dnnl.h>
#include <omp.h>

// 全局oneDNN引擎和流（单例模式）
static dnnl_engine_t g_ln_engine = NULL;
static dnnl_stream_t g_ln_stream = NULL;
static int g_ln_onednn_initialized = 0;

// 初始化oneDNN引擎和流
static int init_ln_onednn() {
    if (g_ln_onednn_initialized) {
        return 0;
    }
    
    dnnl_status_t status = dnnl_engine_create(&g_ln_engine, dnnl_cpu, 0);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create oneDNN engine for layernorm: %d\n", status);
        return -1;
    }
    
    status = dnnl_stream_create(&g_ln_stream, g_ln_engine, dnnl_stream_default_flags);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create oneDNN stream for layernorm: %d\n", status);
        dnnl_engine_destroy(g_ln_engine);
        g_ln_engine = NULL;
        return -1;
    }
    
    g_ln_onednn_initialized = 1;
    return 0;
}

// 清理oneDNN资源
void cleanup_ln_onednn() {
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

/* 主线程预热 */
void op_onednn_warmup_layernorm(void) {
    (void)init_ln_onednn();
}

// LayerNorm实现 (使用oneDNN 3.4.0优化)
void op_layer_norm(const Tensor* input, const Tensor* gamma, const Tensor* beta,
                   Tensor* output, float eps, OpContext* ctx) {
    // input: [B, H, W, C] 或 [B, L, C]
    // gamma, beta: [C]
    // output: [B, H, W, C] 或 [B, L, C]
    
    if (!input || !gamma || !beta || !output) {
        fprintf(stderr, "ERROR: NULL pointer in op_layer_norm!\n");
        fprintf(stderr, "  input=%p, gamma=%p, beta=%p, output=%p\n",
                (void*)input, (void*)gamma, (void*)beta, (void*)output);
        fflush(stderr);
        return;
    }
    
    if (!input->data || !gamma->data || !beta->data || !output->data) {
        fprintf(stderr, "ERROR: NULL data pointer in op_layer_norm!\n");
        fprintf(stderr, "  input->data=%p, gamma->data=%p, beta->data=%p, output->data=%p\n",
                input->data, gamma->data, beta->data, output->data);
        fflush(stderr);
        return;
    }
    
    // 初始化全局engine和stream
    if (init_ln_onednn() != 0) {
        fprintf(stderr, "ERROR: Failed to initialize oneDNN for layernorm\n");
        goto fallback;
    }
    
    dnnl_status_t status;
    
    // 计算维度
    int64_t batch_size = input->shape[0];
    int64_t spatial_size = 1;
    for (int32_t i = 1; i < input->ndim - 1; i++) {
        spatial_size *= input->shape[i];
    }
    int64_t channels = input->shape[input->ndim - 1];
    
    // 创建内存描述符 - oneDNN 3.x使用堆上分配的指针
    dnnl_memory_desc_t src_md = NULL;
    dnnl_memory_desc_t dst_md = NULL;
    dnnl_memory_desc_t scale_md = NULL;
    dnnl_memory_desc_t shift_md = NULL;
    // stat_md 不再创建，传递NULL给primitive_desc_create让oneDNN自动推导
    
    // 构建维度数组
    dnnl_dims_t src_dims;
    dnnl_dims_t scale_dims = {channels};  // scale (gamma): [C]
    dnnl_dims_t shift_dims = {channels};  // shift (beta): [C]
    dnnl_dims_t stat_dims;
    
    int ndims = input->ndim;
    for (int32_t i = 0; i < ndims; i++) {
        src_dims[i] = input->shape[i];
    }
    
    // stat_dims: 去掉最后一个维度 (ndims - 1维)
    // 例如：src是[B, H, W, C]，stat是[B, H, W]
    int stat_ndims = ndims - 1;
    for (int32_t i = 0; i < stat_ndims; i++) {
        stat_dims[i] = input->shape[i];
    }
    
    // 创建内存描述符
    // 使用plain format (nchw for 4D, abc for 3D, ab for 2D)
    dnnl_format_tag_t format_tag;
    if (ndims == 4) {
        format_tag = dnnl_nchw;
    } else if (ndims == 3) {
        format_tag = dnnl_abc;
    } else if (ndims == 2) {
        format_tag = dnnl_ab;
    } else {
        format_tag = dnnl_ab;  // 默认
    }
    
    status = dnnl_memory_desc_create_with_tag(&src_md, ndims, src_dims, dnnl_f32, format_tag);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create src memory desc: %d\n", status);
        goto fallback;
    }
    
    status = dnnl_memory_desc_create_with_tag(&dst_md, ndims, src_dims, dnnl_f32, format_tag);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create dst memory desc: %d\n", status);
        dnnl_memory_desc_destroy(src_md);
        goto fallback;
    }
    
    // scale (gamma): [C] - 1D tensor
    status = dnnl_memory_desc_create_with_tag(&scale_md, 1, scale_dims, dnnl_f32, dnnl_a);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create scale memory desc: %d\n", status);
        dnnl_memory_desc_destroy(dst_md);
        dnnl_memory_desc_destroy(src_md);
        goto fallback;
    }
    
    // shift (beta): [C] - 1D tensor
    status = dnnl_memory_desc_create_with_tag(&shift_md, 1, shift_dims, dnnl_f32, dnnl_a);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create shift memory desc: %d\n", status);
        dnnl_memory_desc_destroy(scale_md);
        dnnl_memory_desc_destroy(dst_md);
        dnnl_memory_desc_destroy(src_md);
        goto fallback;
    }
    
    // stat: 统计值（mean/variance），维度是(ndims - 1)
    // 对于forward_inference，stat_desc应该为NULL，让oneDNN自动推导
    // 保留stat_dims和stat_ndims用于后续可能的查询（如果需要）
    
    // 创建layer normalization primitive descriptor
    // 对于forward_inference，stat_desc应该为NULL，让oneDNN自动推导
    // 根据oneDNN 3.x文档，如果stat_desc为NULL，oneDNN会从src_desc自动推导
    dnnl_primitive_desc_t lnorm_pd;
    unsigned flags = dnnl_use_scale | dnnl_use_shift;
    
    status = dnnl_layer_normalization_forward_primitive_desc_create(
        &lnorm_pd,
        g_ln_engine,
        dnnl_forward_inference,
        src_md,
        dst_md,
        NULL,  // stat_desc: NULL for forward_inference, oneDNN will derive it automatically
        eps,
        flags,
        NULL  // attr
    );
    
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create layer norm primitive desc: %d\n", status);
        dnnl_memory_desc_destroy(shift_md);
        dnnl_memory_desc_destroy(scale_md);
        dnnl_memory_desc_destroy(dst_md);
        dnnl_memory_desc_destroy(src_md);
        goto fallback;
    }
    
    // 创建primitive
    dnnl_primitive_t lnorm;
    status = dnnl_primitive_create(&lnorm, lnorm_pd);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create layer norm primitive: %d\n", status);
        dnnl_primitive_desc_destroy(lnorm_pd);
        dnnl_memory_desc_destroy(shift_md);
        dnnl_memory_desc_destroy(scale_md);
        dnnl_memory_desc_destroy(dst_md);
        dnnl_memory_desc_destroy(src_md);
        goto fallback;
    }
    
    // 查询实际使用的memory descriptors
    const_dnnl_memory_desc_t lnorm_src_md = NULL;
    const_dnnl_memory_desc_t lnorm_dst_md = NULL;
    const_dnnl_memory_desc_t lnorm_scale_md = NULL;
    const_dnnl_memory_desc_t lnorm_shift_md = NULL;
    
    status = dnnl_primitive_desc_query(lnorm_pd, dnnl_query_src_md, 0, &lnorm_src_md);
    if (status != dnnl_success || !lnorm_src_md) {
        fprintf(stderr, "ERROR: Failed to query src memory desc: %d\n", status);
        goto cleanup_onednn;
    }
    
    status = dnnl_primitive_desc_query(lnorm_pd, dnnl_query_dst_md, 0, &lnorm_dst_md);
    if (status != dnnl_success || !lnorm_dst_md) {
        fprintf(stderr, "ERROR: Failed to query dst memory desc: %d\n", status);
        goto cleanup_onednn;
    }
    
    // 查询scale和shift的memory descriptors
    // 在oneDNN 3.x中，scale和shift可能合并为一个weights descriptor
    // 我们需要查询weights_md，它可能包含scale和shift
    status = dnnl_primitive_desc_query(lnorm_pd, dnnl_query_weights_md, 0, &lnorm_scale_md);
    if (status != dnnl_success || !lnorm_scale_md) {
        fprintf(stderr, "ERROR: Failed to query weights (scale) memory desc: %d\n", status);
        goto cleanup_onednn;
    }
    // shift使用相同的descriptor（oneDNN将它们合并为一个weights tensor）
    lnorm_shift_md = lnorm_scale_md;
    
    // 创建内存对象
    dnnl_memory_t src_mem, dst_mem, scale_mem, shift_mem;
    
    status = dnnl_memory_create(&src_mem, lnorm_src_md, g_ln_engine, (void*)input->data);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create src memory: %d\n", status);
        goto cleanup_onednn;
    }
    
    status = dnnl_memory_create(&dst_mem, lnorm_dst_md, g_ln_engine, (void*)output->data);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create dst memory: %d\n", status);
        dnnl_memory_destroy(src_mem);
        goto cleanup_onednn;
    }
    
    // scale和shift使用查询到的memory descriptors（lnorm_scale_md）
    // 注意：oneDNN可能期望scale和shift是连续的，或者使用不同的格式
    // 为了兼容性，我们使用查询到的descriptor
    status = dnnl_memory_create(&scale_mem, lnorm_scale_md, g_ln_engine, (void*)gamma->data);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create scale memory: %d\n", status);
        dnnl_memory_destroy(dst_mem);
        dnnl_memory_destroy(src_mem);
        goto cleanup_onednn;
    }
    
    status = dnnl_memory_create(&shift_mem, lnorm_shift_md, g_ln_engine, (void*)beta->data);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to create shift memory: %d\n", status);
        dnnl_memory_destroy(scale_mem);
        dnnl_memory_destroy(dst_mem);
        dnnl_memory_destroy(src_mem);
        goto cleanup_onednn;
    }
    
    // 执行layer normalization
    // 对于forward_inference，只需要SRC, SCALE, SHIFT, DST四个参数
    // MEAN和VARIANCE是运行时计算的，不需要提供
    dnnl_exec_arg_t args[] = {
        {DNNL_ARG_SRC, src_mem},
        {DNNL_ARG_SCALE, scale_mem},   // gamma
        {DNNL_ARG_SHIFT, shift_mem},   // beta
        {DNNL_ARG_DST, dst_mem},
    };
    
    status = dnnl_primitive_execute(lnorm, g_ln_stream, 4, args);
    if (status != dnnl_success) {
        fprintf(stderr, "ERROR: Failed to execute layer norm primitive: %d\n", status);
    }
    
    // 等待执行完成
    dnnl_stream_wait(g_ln_stream);
    
    // 清理oneDNN资源
    dnnl_memory_destroy(shift_mem);
    dnnl_memory_destroy(scale_mem);
    dnnl_memory_destroy(dst_mem);
    dnnl_memory_destroy(src_mem);
    
cleanup_onednn:
    dnnl_primitive_destroy(lnorm);
    dnnl_primitive_desc_destroy(lnorm_pd);
    dnnl_memory_desc_destroy(shift_md);
    dnnl_memory_desc_destroy(scale_md);
    dnnl_memory_desc_destroy(dst_md);
    dnnl_memory_desc_destroy(src_md);
    return;
    
fallback: {
    // 优化的 fallback 实现
    int64_t batch_size_fallback = input->shape[0];
    int64_t spatial_size_fallback = 1;
    for (int32_t i = 1; i < input->ndim - 1; i++) {
        spatial_size_fallback *= input->shape[i];
    }
    int64_t channels_fallback = input->shape[input->ndim - 1];
    
    const float* in_data_fallback = (const float*)input->data;
    const float* gamma_data_fallback = (const float*)gamma->data;
    const float* beta_data_fallback = (const float*)beta->data;
    float* out_data_fallback = (float*)output->data;
    
    // 优化1: 合并 mean 和 variance 计算到一次遍历
    // 优化2: 使用分块计算提高 cache 命中率
    // 优化3: 循环展开，便于编译器向量化
    #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < batch_size_fallback; b++) {
        for (int64_t s = 0; s < spatial_size_fallback; s++) {
            int64_t offset = (b * spatial_size_fallback + s) * channels_fallback;
            const float* in_ptr = in_data_fallback + offset;
            float* out_ptr = out_data_fallback + offset;
            
            // 优化1: 单次遍历计算 mean 和 sum_sq（Welford's online algorithm）
            double mean = 0.0;
            double m2 = 0.0;  // sum of squared differences
            
            // 优化3: 循环展开（8路），便于 SIMD 向量化
            int64_t c = 0;
            for (; c + 7 < channels_fallback; c += 8) {
                // 展开8次，减少循环开销
                double val0 = (double)in_ptr[c];
                double val1 = (double)in_ptr[c + 1];
                double val2 = (double)in_ptr[c + 2];
                double val3 = (double)in_ptr[c + 3];
                double val4 = (double)in_ptr[c + 4];
                double val5 = (double)in_ptr[c + 5];
                double val6 = (double)in_ptr[c + 6];
                double val7 = (double)in_ptr[c + 7];
                
                // Welford's algorithm for running mean and variance
                double delta0 = val0 - mean;
                mean += delta0 / (double)(c + 1);
                m2 += delta0 * (val0 - mean);
                
                double delta1 = val1 - mean;
                mean += delta1 / (double)(c + 2);
                m2 += delta1 * (val1 - mean);
                
                double delta2 = val2 - mean;
                mean += delta2 / (double)(c + 3);
                m2 += delta2 * (val2 - mean);
                
                double delta3 = val3 - mean;
                mean += delta3 / (double)(c + 4);
                m2 += delta3 * (val3 - mean);
                
                double delta4 = val4 - mean;
                mean += delta4 / (double)(c + 5);
                m2 += delta4 * (val4 - mean);
                
                double delta5 = val5 - mean;
                mean += delta5 / (double)(c + 6);
                m2 += delta5 * (val5 - mean);
                
                double delta6 = val6 - mean;
                mean += delta6 / (double)(c + 7);
                m2 += delta6 * (val6 - mean);
                
                double delta7 = val7 - mean;
                mean += delta7 / (double)(c + 8);
                m2 += delta7 * (val7 - mean);
            }
            
            // 处理剩余元素
            for (; c < channels_fallback; c++) {
                double val = (double)in_ptr[c];
                double delta = val - mean;
                mean += delta / (double)(c + 1);
                m2 += delta * (val - mean);
            }
            
            // 计算 variance 和 inv_std
            double var = m2 / (double)channels_fallback;
            double inv_std = 1.0 / sqrt(var + (double)eps);
            
            // 优化2: 归一化和缩放融合，循环展开（8路）
            c = 0;
            for (; c + 7 < channels_fallback; c += 8) {
                // 预取 gamma 和 beta
                __builtin_prefetch(&gamma_data_fallback[c + 8], 0, 3);
                __builtin_prefetch(&beta_data_fallback[c + 8], 0, 3);
                
                // 展开8次计算
                double norm0 = ((double)in_ptr[c] - mean) * inv_std;
                out_ptr[c] = (float)(norm0 * (double)gamma_data_fallback[c] + (double)beta_data_fallback[c]);
                
                double norm1 = ((double)in_ptr[c + 1] - mean) * inv_std;
                out_ptr[c + 1] = (float)(norm1 * (double)gamma_data_fallback[c + 1] + (double)beta_data_fallback[c + 1]);
                
                double norm2 = ((double)in_ptr[c + 2] - mean) * inv_std;
                out_ptr[c + 2] = (float)(norm2 * (double)gamma_data_fallback[c + 2] + (double)beta_data_fallback[c + 2]);
                
                double norm3 = ((double)in_ptr[c + 3] - mean) * inv_std;
                out_ptr[c + 3] = (float)(norm3 * (double)gamma_data_fallback[c + 3] + (double)beta_data_fallback[c + 3]);
                
                double norm4 = ((double)in_ptr[c + 4] - mean) * inv_std;
                out_ptr[c + 4] = (float)(norm4 * (double)gamma_data_fallback[c + 4] + (double)beta_data_fallback[c + 4]);
                
                double norm5 = ((double)in_ptr[c + 5] - mean) * inv_std;
                out_ptr[c + 5] = (float)(norm5 * (double)gamma_data_fallback[c + 5] + (double)beta_data_fallback[c + 5]);
                
                double norm6 = ((double)in_ptr[c + 6] - mean) * inv_std;
                out_ptr[c + 6] = (float)(norm6 * (double)gamma_data_fallback[c + 6] + (double)beta_data_fallback[c + 6]);
                
                double norm7 = ((double)in_ptr[c + 7] - mean) * inv_std;
                out_ptr[c + 7] = (float)(norm7 * (double)gamma_data_fallback[c + 7] + (double)beta_data_fallback[c + 7]);
            }
            
            // 处理剩余元素
            for (; c < channels_fallback; c++) {
                double normalized = ((double)in_ptr[c] - mean) * inv_std;
                out_ptr[c] = (float)(normalized * (double)gamma_data_fallback[c] + (double)beta_data_fallback[c]);
            }
        }
    }
}
}

#elif defined(USE_SWDNN)
// ===================== SW平台：手动实现（swdnn没有LayerNorm API） =====================
#include <omp.h>

// LayerNorm实现 (手动实现，swdnn没有LayerNorm API)
void op_layer_norm(const Tensor* input, const Tensor* gamma, const Tensor* beta,
                   Tensor* output, float eps, OpContext* ctx) {
    // input: [B, H, W, C] 或 [B, L, C]
    // gamma, beta: [C]
    // output: [B, H, W, C] 或 [B, L, C]
    
    if (!input || !gamma || !beta || !output) {
        #pragma omp master
        {
            fprintf(stderr, "ERROR: NULL pointer in op_layer_norm!\n");
            fprintf(stderr, "  input=%p, gamma=%p, beta=%p, output=%p\n",
                    (void*)input, (void*)gamma, (void*)beta, (void*)output);
            fflush(stderr);
        }
        return;
    }
    
    if (!input->data || !gamma->data || !beta->data || !output->data) {
        #pragma omp master
        {
            fprintf(stderr, "ERROR: NULL data pointer in op_layer_norm!\n");
            fprintf(stderr, "  input->data=%p, gamma->data=%p, beta->data=%p, output->data=%p\n",
                    input->data, gamma->data, beta->data, output->data);
            fflush(stderr);
        }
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
}

#else
#error "No layernorm implementation selected. Please define USE_ONEDNN or USE_SWDNN"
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
