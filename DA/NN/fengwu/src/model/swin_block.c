#include "model.h"
#include "arch_config.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <stdbool.h>

// Swin Transformer Block前向传播
void swin_block_forward(const WindowAttnBlock* block, const Tensor* input, Tensor* output, OpContext* ctx) {
    // input/output: [B, H, W, C]
    if (!block->norm1_gamma || !block->norm1_beta) {
        fprintf(stderr, "ERROR: norm1_gamma or norm1_beta is NULL!\n");
        fflush(stderr);
        // 填充输出为零并返回
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    if (!block->qkv_weight || !block->qkv_bias || !block->proj_weight || !block->proj_bias) {
        fprintf(stderr, "ERROR: qkv_weight, qkv_bias, proj_weight, or proj_bias is NULL!\n");
        fprintf(stderr, "  qkv_weight: %p, qkv_bias: %p, proj_weight: %p, proj_bias: %p\n",
                (void*)block->qkv_weight, (void*)block->qkv_bias,
                (void*)block->proj_weight, (void*)block->proj_bias);
        fflush(stderr);
        // 填充输出为零并返回
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    // 1. LayerNorm1
    Tensor* norm1_out = tensor_create(input->shape, input->ndim, DTYPE_FP32, ctx->numa_node);
    op_layer_norm(input, block->norm1_gamma, block->norm1_beta, norm1_out, 1e-6f, ctx);
    
    // 2. Window Attention
    Tensor* attn_out = tensor_create(input->shape, input->ndim, DTYPE_FP32, ctx->numa_node);
    
    // 创建包含relative position bias和mask的配置
    WindowAttnConfig attn_config_with_bias = block->attn_config;
    attn_config_with_bias.relative_position_bias_table = block->relative_position_bias_table;
    attn_config_with_bias.relative_position_index = block->relative_position_index;
    attn_config_with_bias.attn_mask = block->attn_mask;  // 添加mask
    // use_rope标志已经在block->attn_config中设置
    
    if (!attn_config_with_bias.use_rope) {
        // Swin模式：需要relative position bias
        if (!block->relative_position_bias_table) {
            fprintf(stderr, "WARNING: relative_position_bias_table is NULL in swin_block_forward (Swin mode)\n");
            fflush(stderr);
        }
        if (!block->relative_position_index) {
            fprintf(stderr, "WARNING: relative_position_index is NULL in swin_block_forward (Swin mode)\n");
            fflush(stderr);
        }
        
        if (block->relative_position_bias_table && !block->relative_position_bias_table->data) {
            fprintf(stderr, "ERROR: relative_position_bias_table->data is NULL!\n");
            fflush(stderr);
            memset(output->data, 0, output->size * sizeof(float));
            tensor_destroy(norm1_out);
            return;
        }
        if (block->relative_position_index && !block->relative_position_index->data) {
            fprintf(stderr, "ERROR: relative_position_index->data is NULL!\n");
            fflush(stderr);
            memset(output->data, 0, output->size * sizeof(float));
            tensor_destroy(norm1_out);
            return;
        }
    }
    
    op_window_attention(norm1_out, block->qkv_weight, block->qkv_bias,
                       block->proj_weight, block->proj_bias,
                       attn_out, &attn_config_with_bias, ctx);
    
    // 3. Residual connection (shortcut + attn_out)
    // 使用double累加提高精度，减少累计误差
    Tensor* residual1 = tensor_create(input->shape, input->ndim, DTYPE_FP32, ctx->numa_node);
    const float* input_data = (const float*)input->data;
    const float* attn_data = (const float*)attn_out->data;
    float* residual1_data = (float*)residual1->data;
    
    #pragma omp parallel for num_threads(ctx->num_threads)
    for (int64_t i = 0; i < input->size; i++) {
        double val = (double)input_data[i] + (double)attn_data[i];
        residual1_data[i] = (float)val;
    }
    
    // 4. LayerNorm2
    if (!block->norm2_gamma || !block->norm2_beta) {
        fprintf(stderr, "ERROR: norm2_gamma or norm2_beta is NULL!\n");
        fflush(stderr);
        // 填充输出为零并返回
        memset(output->data, 0, output->size * sizeof(float));
        tensor_destroy(norm1_out);
        tensor_destroy(attn_out);
        tensor_destroy(residual1);
        return;
    }
    
    Tensor* norm2_out = tensor_create(input->shape, input->ndim, DTYPE_FP32, ctx->numa_node);
    op_layer_norm(residual1, block->norm2_gamma, block->norm2_beta, norm2_out, 1e-6f, ctx);
    
    // 5. MLP
    mlp_forward(&block->mlp, norm2_out, output, ctx);
    
    // 6. Residual connection (residual1 + mlp_out)
    // 使用double累加提高精度，减少累计误差
    float* output_data = (float*)output->data;
    #pragma omp parallel for num_threads(ctx->num_threads)
    for (int64_t i = 0; i < output->size; i++) {
        double val = (double)output_data[i] + (double)residual1_data[i];
        output_data[i] = (float)val;
    }
    
    // 清理
    tensor_destroy(norm1_out);
    tensor_destroy(attn_out);
    tensor_destroy(residual1);
    tensor_destroy(norm2_out);
}

// MLP前向传播
void mlp_forward(const MLP* mlp, const Tensor* input, Tensor* output, OpContext* ctx) {
    // input: [B, H, W, C] 或 [B, L, C]
    // fc1: C -> hidden_features
    // GELU
    // fc2: hidden_features -> C
    
    if (!mlp->fc1_weight || !mlp->fc1_bias || !mlp->fc2_weight || !mlp->fc2_bias) {
        fprintf(stderr, "ERROR: MLP weights are NULL!\n");
        fprintf(stderr, "  fc1_weight: %p, fc1_bias: %p, fc2_weight: %p, fc2_bias: %p\n",
                (void*)mlp->fc1_weight, (void*)mlp->fc1_bias,
                (void*)mlp->fc2_weight, (void*)mlp->fc2_bias);
        fflush(stderr);
        // 填充输出为零并返回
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
    
    Tensor* hidden = tensor_create(hidden_shape, input->ndim, DTYPE_FP32, ctx->numa_node);
    op_linear_gelu(input, mlp->fc1_weight, mlp->fc1_bias, hidden, ctx);
    
    // fc2
    // fc2_weight实际shape: [in_features, hidden_features] (PyTorch格式)
    // 需要转置为 [hidden_features, in_features] 才能用于matmul
    
    // 创建转置后的权重
    Tensor* fc2_weight_T = tensor_create((int64_t[]){hidden_features, in_features}, 2, DTYPE_FP32, ctx->numa_node);
    const float* fc2_w_src = (const float*)mlp->fc2_weight->data;
    float* fc2_w_dst = (float*)fc2_weight_T->data;
    
    // 转置: W[i, j] -> W_T[j, i]
    #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
    for (int64_t i = 0; i < in_features; i++) {
        for (int64_t j = 0; j < hidden_features; j++) {
            fc2_w_dst[j * in_features + i] = fc2_w_src[i * hidden_features + j];
        }
    }
    
    // Reshape为2D
    int64_t matmul_shape_a[] = {batch_size * spatial_size, hidden_features};
    int64_t matmul_shape_b[] = {hidden_features, in_features};
    int64_t matmul_shape_c[] = {batch_size * spatial_size, in_features};
    
    Tensor temp_a = {hidden->data, matmul_shape_a, NULL, 2, DTYPE_FP32, batch_size * spatial_size * hidden_features, -1, 0};
    Tensor temp_b = {fc2_weight_T->data, matmul_shape_b, NULL, 2, DTYPE_FP32, hidden_features * in_features, -1, 0};
    Tensor temp_c = {output->data, matmul_shape_c, NULL, 2, DTYPE_FP32, batch_size * spatial_size * in_features, -1, 0};
    
    op_matmul(&temp_a, &temp_b, &temp_c, ctx);
    
    // 释放转置后的权重
    tensor_destroy(fc2_weight_T);
    
    // 加bias
    // 使用double累加提高精度，减少累计误差
    const float* bias_data = (const float*)mlp->fc2_bias->data;
    float* out_data = (float*)output->data;
    
    #pragma omp parallel for num_threads(ctx->num_threads)
    for (int64_t i = 0; i < batch_size * spatial_size; i++) {
        for (int64_t c = 0; c < in_features; c++) {
            double val = (double)out_data[i * in_features + c] + (double)bias_data[c];
            out_data[i * in_features + c] = (float)val;
        }
    }
    
    tensor_destroy(hidden);
}

// Patch Embedding前向传播
void patch_embed_forward(const PatchEmbed* layer, const Tensor* input, Tensor* output, OpContext* ctx) {
    // input: [B, C_in, H, W]
    // output: [B, L, C_out] where L = (H/stride) * (W/stride) - 修复：输出格式改为[B,L,C]与Python一致
    
    // 检查输入张量有效性
    if (!input || !output || !input->data || !output->data) {
        fprintf(stderr, "ERROR: Invalid input/output tensors!\n");
        return;
    }
    
    // 检查权重是否已加载
    if (!layer->weight) {
        fprintf(stderr, "ERROR: patch_embed weight is NULL!\n");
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
    Tensor* conv_out = tensor_create(conv_out_shape, 4, DTYPE_FP32, ctx->numa_node);
    
    if (!conv_out) {
        fprintf(stderr, "ERROR: Failed to create conv_out tensor!\n");
        return;
    }
    
    op_conv2d(input, layer->weight, layer->bias, conv_out, 
              layer->stride[0], layer->stride[1], 0, 0, ctx);
    
    const float* conv_data = (const float*)conv_out->data;
    if (!conv_data) {
        fprintf(stderr, "ERROR: conv_out data pointer is NULL!\n");
        tensor_destroy(conv_out);
        return;
    }
    
    float* out_data = (float*)output->data;
    if (!out_data) {
        fprintf(stderr, "ERROR: output data pointer is NULL!\n");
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
}

// Patch Merging前向传播
void patch_merging_forward(const PatchMerging* layer, const Tensor* input, Tensor* output, OpContext* ctx) {
    // input: [B, H, W, C]
    // output: [B, H/2, W/2, 2*C]
    
    int64_t B = input->shape[0];
    int64_t H = input->shape[1];
    int64_t W = input->shape[2];
    int64_t C = input->shape[3];
    
    const float* in_data = (const float*)input->data;
    
    // 分割成4个部分并拼接
    int64_t concat_shape[] = {B, H/2, W/2, 4*C};
    Tensor* concat = tensor_create(concat_shape, 4, DTYPE_FP32, ctx->numa_node);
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
    
    // LayerNorm
    Tensor* norm_out = tensor_create(concat_shape, 4, DTYPE_FP32, ctx->numa_node);
    op_layer_norm(concat, layer->norm_gamma, layer->norm_beta, norm_out, 1e-6f, ctx);
    
    if (!layer->reduction_weight || !layer->reduction_weight->data) {
        fprintf(stderr, "ERROR: reduction_weight is NULL in patch_merging_forward!\n");
        fflush(stderr);
        // 填充输出为零
        memset(output->data, 0, output->size * sizeof(float));
        tensor_destroy(concat);
        tensor_destroy(norm_out);
        return;
    }
    
    // Linear reduction: 4*C -> 2*C
    // PyTorch Linear: output = input @ weight.T
    // weight shape: [2*C, 4*C] (out_features x in_features)
    // input shape: [BL, 4*C]
    // 我们需要计算: [BL, 4*C] @ [2*C, 4*C].T = [BL, 4*C] @ [4*C, 2*C]
    // 所以需要转置权重
    int64_t BL = B * (H/2) * (W/2);
    int64_t out_C = 2 * C;
    int64_t in_C = 4 * C;
    
    // 转置权重: [2*C, 4*C] -> [4*C, 2*C]
    float* weight_T = (float*)malloc(in_C * out_C * sizeof(float));
    const float* weight = (const float*)layer->reduction_weight->data;
    
    for (int64_t i = 0; i < out_C; i++) {
        for (int64_t j = 0; j < in_C; j++) {
            weight_T[j * out_C + i] = weight[i * in_C + j];
        }
    }
    
    // Matmul: [BL, 4*C] @ [4*C, 2*C] = [BL, 2*C]
    int64_t matmul_shape_a[] = {BL, in_C};
    int64_t matmul_shape_b[] = {in_C, out_C};
    int64_t matmul_shape_c[] = {BL, out_C};
    
    Tensor temp_a = {norm_out->data, matmul_shape_a, NULL, 2, DTYPE_FP32, BL * in_C, -1, 0};
    Tensor temp_b = {weight_T, matmul_shape_b, NULL, 2, DTYPE_FP32, in_C * out_C, -1, 0};
    Tensor temp_c = {output->data, matmul_shape_c, NULL, 2, DTYPE_FP32, BL * out_C, -1, 0};
    
    op_matmul(&temp_a, &temp_b, &temp_c, ctx);
    
    free(weight_T);
    
    tensor_destroy(concat);
    tensor_destroy(norm_out);
}

// Patch Expand前向传播
void patch_expand_forward(const PatchExpand* layer, const Tensor* input, Tensor* output, OpContext* ctx) {
    // input: [B, H, W, C]
    // output: [B, 2*H, 2*W, C/2]
    
    int64_t B = input->shape[0];
    int64_t H = input->shape[1];
    int64_t W = input->shape[2];
    int64_t C = input->shape[3];
    
    // Linear expand: C -> 2*C
    int64_t BL = B * H * W;
    int64_t expand_shape[] = {B, H, W, 2*C};
    Tensor* expanded = tensor_create(expand_shape, 4, DTYPE_FP32, ctx->numa_node);
    
    int64_t matmul_shape_a[] = {BL, C};
    int64_t matmul_shape_b[] = {C, 2*C};
    int64_t matmul_shape_c[] = {BL, 2*C};
    
    Tensor temp_a = {(void*)input->data, matmul_shape_a, NULL, 2, DTYPE_FP32, BL * C, -1, 0};
    Tensor temp_b = {(void*)layer->expand_weight->data, matmul_shape_b, NULL, 2, DTYPE_FP32, C * 2 * C, -1, 0};
    Tensor temp_c = {expanded->data, matmul_shape_c, NULL, 2, DTYPE_FP32, BL * 2 * C, -1, 0};
    
    op_matmul(&temp_a, &temp_b, &temp_c, ctx);
    
    // Rearrange: [B, H, W, 2*C] -> [B, 2*H, 2*W, C/2]
    // 将2*C拆分为 (2, 2, C/2)，然后重排
    const float* exp_data = (const float*)expanded->data;
    float* out_data = (float*)output->data;
    
    #pragma omp parallel for collapse(3) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t h = 0; h < H; h++) {
            for (int64_t w = 0; w < W; w++) {
                for (int64_t p1 = 0; p1 < 2; p1++) {
                    for (int64_t p2 = 0; p2 < 2; p2++) {
                        for (int64_t c = 0; c < C/2; c++) {
                            int64_t src_idx = ((b * H + h) * W + w) * 2 * C + 
                                            (p1 * 2 + p2) * (C/2) + c;
                            int64_t dst_idx = ((b * (2*H) + h*2+p1) * (2*W) + w*2+p2) * (C/2) + c;
                            out_data[dst_idx] = exp_data[src_idx];
                        }
                    }
                }
            }
        }
    }
    
    // LayerNorm
    Tensor* norm_out = tensor_create(output->shape, output->ndim, DTYPE_FP32, ctx->numa_node);
    op_layer_norm(output, layer->norm_gamma, layer->norm_beta, norm_out, 1e-6f, ctx);
    memcpy(output->data, norm_out->data, norm_out->size * sizeof(float));
    
    tensor_destroy(expanded);
    tensor_destroy(norm_out);
}
