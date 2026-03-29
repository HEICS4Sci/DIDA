#ifndef FENGWU_OPERATORS_H
#define FENGWU_OPERATORS_H

#include "tensor.h"
#include "arch_config.h"

#if defined(USE_ONEDNN)
/* 在主线程启动时调用，避免在 OpenMP 工作线程中首次创建 engine 触发 DPC++ "0 cpu devices" 报错 */
void op_onednn_warmup_matmul(void);
void op_onednn_warmup_conv(void);
void op_onednn_warmup_activation(void);
void op_onednn_warmup_layernorm(void);
#endif

// 算子上下文 (用于算子融合和优化)
typedef struct {
    int32_t num_threads;     // 线程数
    int32_t numa_node;       // NUMA节点
    int32_t use_hbm;         // 1=激活tensor从HBM池分配，0=DDR
    void* workspace;         // 工作空间
    size_t workspace_size;   // 工作空间大小
} OpContext;

// ==================== 基础算子 ====================

// 卷积算子 (使用oneDNN优化)
void op_conv2d(const Tensor* input, const Tensor* weight, const Tensor* bias,
               Tensor* output, int32_t stride_h, int32_t stride_w,
               int32_t pad_h, int32_t pad_w, OpContext* ctx);

// 转置卷积 (用于上采样)
void op_conv_transpose2d(const Tensor* input, const Tensor* weight, const Tensor* bias,
                         Tensor* output, int32_t stride_h, int32_t stride_w,
                         int32_t pad_h, int32_t pad_w, OpContext* ctx);

// 矩阵乘法 (使用SME优化)
void op_matmul(const Tensor* a, const Tensor* b, Tensor* c, OpContext* ctx);

// 矩阵乘法核心函数 (直接使用oneDNN)
void op_matmul_sme_kernel(const float* A, const float* B, float* C,
                          int64_t M, int64_t N, int64_t K);

// Batch MatMul (用于注意力机制)
void op_batch_matmul(const Tensor* a, const Tensor* b, Tensor* c, OpContext* ctx);

// ==================== 激活函数 ====================

void op_gelu(const Tensor* input, Tensor* output, OpContext* ctx);
void op_softmax(const Tensor* input, Tensor* output, int32_t dim, OpContext* ctx);
void op_dropout(const Tensor* input, Tensor* output, float p, OpContext* ctx);

// ==================== 归一化 ====================

void op_layer_norm(const Tensor* input, const Tensor* gamma, const Tensor* beta,
                   Tensor* output, float eps, OpContext* ctx);

// ==================== 注意力机制 ====================

// Window Attention (Swin Transformer核心)
typedef struct {
    int32_t window_size[2];  // 窗口大小 [H, W]
    int32_t shift_size[2];   // 移位大小
    int32_t num_heads;       // 注意力头数
    float scale;             // 缩放因子
    const Tensor* relative_position_bias_table;  // 相对位置偏置表 (Swin模式)
    const Tensor* relative_position_index;       // 相对位置索引 (Swin模式)
    const Tensor* attn_mask;  // [num_windows, N, N] - attention mask for shifted windows
    int32_t use_rope;        // 0: 使用relative position bias (Swin), 1: 使用RoPE

    // 预计算的RoPE sin/cos表 (use_rope=1时使用)
    // 在模型初始化时由 model_precompute_rope_tables() 填充
    // shape: [window_h * window_w, dim_size]，float精度
    float* rope_sin1;        // [N, dim1_size]
    float* rope_cos1;        // [N, dim1_size]
    float* rope_sin2;        // [N, dim2_size]
    float* rope_cos2;        // [N, dim2_size]
    int32_t rope_dim1_size;  // head_dim / 4
    int32_t rope_dim2_size;  // head_dim / 4 (或 head_dim/2 - dim1_size)
    
    // FP16 权重指针（用于混合精度 shgemm）
    // 在 model_convert_weights_to_fp16() 中填充
    void* qkv_weight_fp16;   // qkv_weight 的 FP16 版本
    void* proj_weight_fp16;  // proj_weight 的 FP16 版本
} WindowAttnConfig;

void op_window_attention(const Tensor* input, const Tensor* qkv_weight, const Tensor* qkv_bias,
                         const Tensor* proj_weight, const Tensor* proj_bias,
                         Tensor* output, const WindowAttnConfig* config, OpContext* ctx,
                         Tensor** input_to_free);

// RoPE 2D位置编码 (原始版本，已废弃)
void op_rope_2d(Tensor* q, Tensor* k, int32_t dim, OpContext* ctx);

// RoPE 2D位置编码 (新版本，与Python rope2实现一致)
// 输入: q/k shape [B*num_windows, num_heads, N, head_dim]
// 需要先reshape到[B*num_windows*num_heads, window_h, window_w, head_dim]应用RoPE
// 然后reshape回[B*num_windows, num_heads, N, head_dim]
// 预计算表参数: 如果 pre_sin1 != NULL，使用预计算的 float 表；否则动态计算
void op_rope_2d_window(Tensor* q, Tensor* k, int32_t window_h, int32_t window_w, OpContext* ctx,
                       const float* pre_sin1, const float* pre_cos1,
                       const float* pre_sin2, const float* pre_cos2,
                       int32_t dim1_size_hint, int32_t dim2_size_hint);

// ==================== 窗口操作 ====================

void op_window_partition(const Tensor* input, Tensor* output, int32_t window_h, int32_t window_w);
void op_window_reverse(const Tensor* input, Tensor* output, int32_t window_h, int32_t window_w,
                       int32_t H, int32_t W);

// ==================== 融合算子 (提高性能) ====================

// LayerNorm + Linear (融合)
void op_layernorm_linear(const Tensor* input, const Tensor* gamma, const Tensor* beta,
                         const Tensor* weight, const Tensor* bias,
                         Tensor* output, float eps, OpContext* ctx);

// Linear + GELU (融合)
// weight: [C_out, C_in] (PyTorch格式), weight_T: [C_in, C_out] (预转置，可选)
// 如果 weight_T 非 NULL，直接使用预转置权重，跳过动态转置
void op_linear_gelu(const Tensor* input, const Tensor* weight, const Tensor* bias,
                    const Tensor* weight_T, Tensor* output, OpContext* ctx);

// QKV投影 (融合三个Linear)
void op_qkv_projection(const Tensor* input, const Tensor* weight, const Tensor* bias,
                       Tensor* q, Tensor* k, Tensor* v, OpContext* ctx);

// ==================== 工具算子 ====================

void op_reshape(const Tensor* input, Tensor* output, int64_t* new_shape, int32_t new_ndim);
void op_transpose(const Tensor* input, Tensor* output, int32_t* perm);
void op_concat(const Tensor** inputs, int32_t num_inputs, Tensor* output, int32_t axis);
void op_split(const Tensor* input, Tensor** outputs, int32_t num_outputs, int32_t axis);

#endif // FENGWU_OPERATORS_H
