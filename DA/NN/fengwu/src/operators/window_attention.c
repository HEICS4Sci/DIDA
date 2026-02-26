#include "operators.h"
#include "arch_config.h"
#include <math.h>
#include <string.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

// ==================== RoPE 2D 实现 ====================

// RoPE 2D位置编码 (与Python rope2实现一致)
// 输入: q/k shape [B*num_windows, num_heads, N, head_dim]
// 需要reshape到 [B*num_windows*num_heads, window_h, window_w, head_dim] 应用RoPE
void op_rope_2d_window(Tensor* q, Tensor* k, int32_t window_h, int32_t window_w, OpContext* ctx) {
    int64_t B_nW = q->shape[0];  // B * num_windows
    int64_t num_heads = q->shape[1];
    int64_t N = q->shape[2];
    int64_t head_dim = q->shape[3];
    
    // 验证N = window_h * window_w
    if (N != window_h * window_w) {
        fprintf(stderr, "ERROR: N (%ld) != window_h * window_w (%d * %d = %d)\n",
                N, window_h, window_w, window_h * window_w);
        return;
    }
    
    // 计算RoPE参数
    int32_t half_size = head_dim / 2;
    int32_t dim1_size = half_size / 2;
    int32_t dim2_size = half_size - dim1_size;
    
    // 预计算sin/cos表 [window_h, window_w, dim1_size/dim2_size]
    // 使用double精度存储，提高计算精度
    double* sin1 = (double*)malloc(window_h * window_w * dim1_size * sizeof(double));
    double* cos1 = (double*)malloc(window_h * window_w * dim1_size * sizeof(double));
    double* sin2 = (double*)malloc(window_h * window_w * dim2_size * sizeof(double));
    double* cos2 = (double*)malloc(window_h * window_w * dim2_size * sizeof(double));
    
    // 生成坐标和频率
    // 修复：使用double精度计算，并且频率计算与Python一致
    // Python: freq_seq = torch.arange(0, dim_size) / dim_size
    // 所以 freq_seq 范围是 [0, (dim_size-1)/dim_size]，不包括1.0
    for (int32_t h = 0; h < window_h; h++) {
        for (int32_t w = 0; w < window_w; w++) {
            int32_t pos = h * window_w + w;
            
            // 维度1的sin/cos (对应h坐标)
            for (int32_t d = 0; d < dim1_size; d++) {
                double freq_seq = (double)d / (double)dim1_size;
                double inv_freq = pow(10000.0, -freq_seq);
                double angle = (double)h * inv_freq;
                sin1[pos * dim1_size + d] = sin(angle);
                cos1[pos * dim1_size + d] = cos(angle);
            }
            
            // 维度2的sin/cos (对应w坐标)
            for (int32_t d = 0; d < dim2_size; d++) {
                double freq_seq = (double)d / (double)dim2_size;
                double inv_freq = pow(10000.0, -freq_seq);
                double angle = (double)w * inv_freq;
                sin2[pos * dim2_size + d] = sin(angle);
                cos2[pos * dim2_size + d] = cos(angle);
            }
        }
    }
    
    // 应用RoPE到Q和K
    // Python: q.reshape(-1, window_h, window_w, head_dim)
    // 这里 -1 = B_nW * num_heads
    // 所以我们需要遍历: [B_nW, num_heads, N, head_dim]
    // 其中 N 的索引 n 对应 window中的位置 (h, w)，其中 h = n / window_w, w = n % window_w
    
    float* q_data = (float*)q->data;
    float* k_data = (float*)k->data;
    
    // 使用 schedule(static) 确保负载均衡
    #pragma omp parallel for collapse(3) schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B_nW; b++) {
        for (int64_t h_idx = 0; h_idx < num_heads; h_idx++) {
            for (int64_t n = 0; n < N; n++) {
                // 计算window内的位置
                int32_t h_pos = n / window_w;
                int32_t w_pos = n % window_w;
                int32_t pos = h_pos * window_w + w_pos;
                
                // Q的指针
                float* q_ptr = q_data + ((b * num_heads + h_idx) * N + n) * head_dim;
                float* k_ptr = k_data + ((b * num_heads + h_idx) * N + n) * head_dim;
                
                // 创建临时数组保存原始值
                float temp_q[head_dim];
                float temp_k[head_dim];
                memcpy(temp_q, q_ptr, head_dim * sizeof(float));
                memcpy(temp_k, k_ptr, head_dim * sizeof(float));
                
                // 应用RoPE变换
                // Python: x.split([dim1_size, dim2_size, dim1_size, dim2_size], dim=-1)
                // 分割: x11, x21, x12, x22
                // x11: [0:dim1_size]
                // x21: [dim1_size:dim1_size+dim2_size]
                // x12: [dim1_size+dim2_size:dim1_size+dim2_size+dim1_size]
                // x22: [dim1_size+dim2_size+dim1_size:head_dim]
                
                // Python: res = [x11*cos1 - x12*sin1, x21*cos2 - x22*sin2,
                //                x12*cos1 + x11*sin1, x22*cos2 + x21*sin2]
                
                // 使用double精度计算，减少累积误差
                // 第一部分: x11*cos1 - x12*sin1
                for (int32_t d = 0; d < dim1_size; d++) {
                    double s1 = sin1[pos * dim1_size + d];
                    double c1 = cos1[pos * dim1_size + d];
                    
                    double q11 = (double)temp_q[d];
                    double q12 = (double)temp_q[dim1_size + dim2_size + d];
                    q_ptr[d] = (float)(q11 * c1 - q12 * s1);
                    
                    double k11 = (double)temp_k[d];
                    double k12 = (double)temp_k[dim1_size + dim2_size + d];
                    k_ptr[d] = (float)(k11 * c1 - k12 * s1);
                }
                
                // 第二部分: x21*cos2 - x22*sin2
                for (int32_t d = 0; d < dim2_size; d++) {
                    double s2 = sin2[pos * dim2_size + d];
                    double c2 = cos2[pos * dim2_size + d];
                    
                    double q21 = (double)temp_q[dim1_size + d];
                    double q22 = (double)temp_q[dim1_size + dim2_size + dim1_size + d];
                    q_ptr[dim1_size + d] = (float)(q21 * c2 - q22 * s2);
                    
                    double k21 = (double)temp_k[dim1_size + d];
                    double k22 = (double)temp_k[dim1_size + dim2_size + dim1_size + d];
                    k_ptr[dim1_size + d] = (float)(k21 * c2 - k22 * s2);
                }
                
                // 第三部分: x12*cos1 + x11*sin1
                for (int32_t d = 0; d < dim1_size; d++) {
                    double s1 = sin1[pos * dim1_size + d];
                    double c1 = cos1[pos * dim1_size + d];
                    
                    double q11 = (double)temp_q[d];
                    double q12 = (double)temp_q[dim1_size + dim2_size + d];
                    q_ptr[dim1_size + dim2_size + d] = (float)(q12 * c1 + q11 * s1);
                    
                    double k11 = (double)temp_k[d];
                    double k12 = (double)temp_k[dim1_size + dim2_size + d];
                    k_ptr[dim1_size + dim2_size + d] = (float)(k12 * c1 + k11 * s1);
                }
                
                // 第四部分: x22*cos2 + x21*sin2
                for (int32_t d = 0; d < dim2_size; d++) {
                    double s2 = sin2[pos * dim2_size + d];
                    double c2 = cos2[pos * dim2_size + d];
                    
                    double q21 = (double)temp_q[dim1_size + d];
                    double q22 = (double)temp_q[dim1_size + dim2_size + dim1_size + d];
                    q_ptr[dim1_size + dim2_size + dim1_size + d] = (float)(q22 * c2 + q21 * s2);
                    
                    double k21 = (double)temp_k[dim1_size + d];
                    double k22 = (double)temp_k[dim1_size + dim2_size + dim1_size + d];
                    k_ptr[dim1_size + dim2_size + dim1_size + d] = (float)(k22 * c2 + k21 * s2);
                }
            }
        }
    }
    
    free(sin1);
    free(cos1);
    free(sin2);
    free(cos2);
}

// ==================== Window操作实现 ====================
void op_window_partition(const Tensor* input, Tensor* output, int32_t window_h, int32_t window_w) {
    // input: [B, H, W, C]
    // output: [B*num_windows, window_h, window_w, C]
    
    int64_t B = input->shape[0];
    int64_t H = input->shape[1];
    int64_t W = input->shape[2];
    int64_t C = input->shape[3];
    
    int64_t num_h = H / window_h;
    int64_t num_w = W / window_w;
    
    const float* in_data = (const float*)input->data;
    float* out_data = (float*)output->data;
    
    // schedule(static) 保证与 Python 一致的遍历顺序，避免最小值位置偏移
    #pragma omp parallel for collapse(4) schedule(static)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t nh = 0; nh < num_h; nh++) {
            for (int64_t nw = 0; nw < num_w; nw++) {
                for (int64_t wh = 0; wh < window_h; wh++) {
                    for (int64_t ww = 0; ww < window_w; ww++) {
                        int64_t h = nh * window_h + wh;
                        int64_t w = nw * window_w + ww;
                        
                        int64_t in_idx = ((b * H + h) * W + w) * C;
                        int64_t out_idx = (((b * num_h + nh) * num_w + nw) * window_h + wh) * window_w * C + ww * C;
                        
                        memcpy(&out_data[out_idx], &in_data[in_idx], C * sizeof(float));
                    }
                }
            }
        }
    }
}

// Window Reverse实现
void op_window_reverse(const Tensor* input, Tensor* output, int32_t window_h, int32_t window_w,
                       int32_t H, int32_t W) {
    // input: [B*num_windows, window_h, window_w, C]
    // output: [B, H, W, C]
    
    int64_t C = input->shape[3];
    int64_t num_h = H / window_h;
    int64_t num_w = W / window_w;
    int64_t B = output->shape[0];
    
    const float* in_data = (const float*)input->data;
    float* out_data = (float*)output->data;
    
    // schedule(static) 保证与 Python 一致的遍历顺序，避免最小值位置偏移
    #pragma omp parallel for collapse(4) schedule(static)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t nh = 0; nh < num_h; nh++) {
            for (int64_t nw = 0; nw < num_w; nw++) {
                for (int64_t wh = 0; wh < window_h; wh++) {
                    for (int64_t ww = 0; ww < window_w; ww++) {
                        int64_t h = nh * window_h + wh;
                        int64_t w = nw * window_w + ww;
                        
                        int64_t in_idx = (((b * num_h + nh) * num_w + nw) * window_h + wh) * window_w * C + ww * C;
                        int64_t out_idx = ((b * H + h) * W + w) * C;
                        
                        memcpy(&out_data[out_idx], &in_data[in_idx], C * sizeof(float));
                    }
                }
            }
        }
    }
}

// Cyclic Shift (torch.roll)
// torch.roll(x, shifts=s, dims=d) 表示 output[i] = input[i - s]
// 在window_attention中调用时传入 -shift_size，所以实际是 output[i] = input[i + shift_size]
void op_cyclic_shift(const Tensor* input, Tensor* output, int32_t shift_h, int32_t shift_w) {
    // input/output: [B, H, W, C]
    int64_t B = input->shape[0];
    int64_t H = input->shape[1];
    int64_t W = input->shape[2];
    int64_t C = input->shape[3];
    
    const float* in_data = (const float*)input->data;
    float* out_data = (float*)output->data;
    
    #pragma omp parallel for collapse(3) schedule(static)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t h = 0; h < H; h++) {
            for (int64_t w = 0; w < W; w++) {
                // torch.roll(x, shifts=s) 表示 output[i] = input[i - s]
                // 所以 src_h = (h - shift_h + H) % H
                int64_t src_h = (h - shift_h + H) % H;
                int64_t src_w = (w - shift_w + W) % W;
                
                int64_t src_idx = ((b * H + src_h) * W + src_w) * C;
                int64_t dst_idx = ((b * H + h) * W + w) * C;
                
                memcpy(&out_data[dst_idx], &in_data[src_idx], C * sizeof(float));
            }
        }
    }
}

// Window Attention完整实现
void op_window_attention(const Tensor* input, const Tensor* qkv_weight, const Tensor* qkv_bias,
                         const Tensor* proj_weight, const Tensor* proj_bias,
                         Tensor* output, const WindowAttnConfig* config, OpContext* ctx) {
    // input: [B, H, W, C]
    int64_t B = input->shape[0];
    int64_t H = input->shape[1];
    int64_t W = input->shape[2];
    int64_t C = input->shape[3];
    
    int32_t window_size_h = config->window_size[0];
    int32_t window_size_w = config->window_size[1];
    int32_t num_heads = config->num_heads;
    int32_t head_dim = C / num_heads;
    float scale = config->scale;
    
    // 计算需要填充多少才能使H和W被window_size整除
    int64_t pad_h = (window_size_h - H % window_size_h) % window_size_h;
    int64_t pad_w = (window_size_w - W % window_size_w) % window_size_w;
    
    int64_t padded_H = H + pad_h;
    int64_t padded_W = W + pad_w;
    
    // 如果需要填充，创建一个填充后的张量
    Tensor* padded_input = NULL;
    if (pad_h > 0 || pad_w > 0) {
        int64_t padded_shape[] = {B, padded_H, padded_W, C};
        padded_input = tensor_create(padded_shape, 4, DTYPE_FP32, ctx->numa_node);
        
        // 复制原始数据并填充0
        const float* orig_data = (const float*)input->data;
        float* padded_data = (float*)padded_input->data;
        
        #pragma omp parallel for collapse(3) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B; b++) {
            for (int64_t h = 0; h < padded_H; h++) {
                for (int64_t w = 0; w < padded_W; w++) {
                    for (int64_t c = 0; c < C; c++) {
                        int64_t padded_idx = ((b * padded_H + h) * padded_W + w) * C + c;
                        if (h < H && w < W) {
                            int64_t orig_idx = ((b * H + h) * W + w) * C + c;
                            padded_data[padded_idx] = orig_data[orig_idx];
                        } else {
                            // 填充区域设为0
                            padded_data[padded_idx] = 0.0f;
                        }
                    }
                }
            }
        }
    } else {
        // 不需要填充，直接使用原输入
        padded_input = (Tensor*)input;
    }
    
    // 使用填充后的尺寸
    int64_t pH = padded_H;
    int64_t pW = padded_W;
    
    // 验证输入参数（现在应该是可以整除的）
    if (pH % window_size_h != 0 || pW % window_size_w != 0) {
        fprintf(stderr, "Error: After padding, H and W must be divisible by window_size\n");
        if (pad_h > 0 || pad_w > 0) {
            tensor_destroy(padded_input);
        }
        return;
    }
    
    // 1. Cyclic shift (如果需要)
    Tensor* shifted_x = NULL;
    if (config->shift_size[0] > 0) {
        shifted_x = tensor_create(padded_input->shape, padded_input->ndim, DTYPE_FP32, ctx->numa_node);
        op_cyclic_shift(padded_input, shifted_x, -config->shift_size[0], -config->shift_size[1]);
    } else {
        shifted_x = padded_input;
    }
    
    // 2. Window partition
    int64_t num_windows = (pH / window_size_h) * (pW / window_size_w);
    int64_t window_shape[] = {B * num_windows, window_size_h, window_size_w, C};
    Tensor* x_windows = tensor_create(window_shape, 4, DTYPE_FP32, ctx->numa_node);
    op_window_partition(shifted_x, x_windows, window_size_h, window_size_w);
    
    // 3. Reshape为 [nW*B, N, C], N = window_size_h * window_size_w
    int64_t N = window_size_h * window_size_w;
    int64_t reshape_shape[] = {B * num_windows, N, C};
    Tensor x_reshaped = {x_windows->data, reshape_shape, NULL, 3, DTYPE_FP32, B * num_windows * N * C, -1, 0};
    
    // 4. QKV projection
    // qkv_weight: [3*C, C], qkv_bias: [3*C]
    int64_t qkv_shape[] = {B * num_windows, N, 3 * C};
    Tensor* qkv = tensor_create(qkv_shape, 3, DTYPE_FP32, ctx->numa_node);
    
    // Linear: qkv = x @ qkv_weight.T + qkv_bias
    // qkv_weight实际shape: [3*C, C] (PyTorch格式)
    // 需要转置为 [C, 3*C] 才能用于matmul
    
    // 创建转置后的权重
    Tensor* qkv_weight_T = tensor_create((int64_t[]){C, 3 * C}, 2, DTYPE_FP32, ctx->numa_node);
    const float* w_src = (const float*)qkv_weight->data;
    float* w_dst = (float*)qkv_weight_T->data;
    
    // 转置: W[i, j] -> W_T[j, i]
    // 使用 schedule(static) 确保负载均衡
    #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
    for (int64_t i = 0; i < 3 * C; i++) {
        for (int64_t j = 0; j < C; j++) {
            w_dst[j * (3 * C) + i] = w_src[i * C + j];
        }
    }
    
    int64_t matmul_shape_a[] = {B * num_windows * N, C};
    int64_t matmul_shape_b[] = {C, 3 * C};
    int64_t matmul_shape_c[] = {B * num_windows * N, 3 * C};
    
    Tensor temp_a = {x_reshaped.data, matmul_shape_a, NULL, 2, DTYPE_FP32, B * num_windows * N * C, -1, 0};
    Tensor temp_b = {qkv_weight_T->data, matmul_shape_b, NULL, 2, DTYPE_FP32, C * 3 * C, -1, 0};
    Tensor temp_c = {qkv->data, matmul_shape_c, NULL, 2, DTYPE_FP32, B * num_windows * N * 3 * C, -1, 0};
    
    op_matmul(&temp_a, &temp_b, &temp_c, ctx);
    
    // 释放转置后的权重
    tensor_destroy(qkv_weight_T);
    
    // 加bias
    // 使用double累加提高精度，减少累计误差
    const float* bias_data = (const float*)qkv_bias->data;
    float* qkv_data = (float*)qkv->data;
    #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
    for (int64_t i = 0; i < B * num_windows * N; i++) {
        for (int64_t c = 0; c < 3 * C; c++) {
            double val = (double)qkv_data[i * 3 * C + c] + (double)bias_data[c];
            qkv_data[i * 3 * C + c] = (float)val;
        }
    }
    
    // 5. Reshape和permute: [nW*B, N, 3*C] -> 分离Q, K, V
    // 分离Q, K, V: [nW*B, num_heads, N, head_dim]
    Tensor* q = tensor_create((int64_t[]){B * num_windows, num_heads, N, head_dim}, 4, DTYPE_FP32, ctx->numa_node);
    Tensor* k = tensor_create((int64_t[]){B * num_windows, num_heads, N, head_dim}, 4, DTYPE_FP32, ctx->numa_node);
    Tensor* v = tensor_create((int64_t[]){B * num_windows, num_heads, N, head_dim}, 4, DTYPE_FP32, ctx->numa_node);
    
    float* q_data = (float*)q->data;
    float* k_data = (float*)k->data;
    float* v_data = (float*)v->data;
    
    // 优化的分离方式：直接从qkv_data中提取
    // 优化：改变循环顺序，提高cache命中率，使用循环展开
    // 使用 schedule(static) 确保负载均衡
    #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B * num_windows; b++) {
        for (int64_t h = 0; h < num_heads; h++) {
            int64_t q_base = ((b * num_heads + h) * N) * head_dim;
            int64_t k_base = q_base;
            int64_t v_base = q_base;
            int64_t qkv_base_offset = h * head_dim;
            
            for (int64_t n = 0; n < N; n++) {
                int64_t qkv_src_base = (b * N + n) * 3 * C + qkv_base_offset;
                int64_t q_dst_base = q_base + n * head_dim;
                int64_t k_dst_base = k_base + n * head_dim;
                int64_t v_dst_base = v_base + n * head_dim;
                
                // 循环展开（4路），提高性能
                int64_t d = 0;
                for (; d + 3 < head_dim; d += 4) {
                    q_data[q_dst_base + d] = qkv_data[qkv_src_base + d];
                    k_data[k_dst_base + d] = qkv_data[qkv_src_base + C + d];
                    v_data[v_dst_base + d] = qkv_data[qkv_src_base + 2 * C + d];
                    
                    q_data[q_dst_base + d + 1] = qkv_data[qkv_src_base + d + 1];
                    k_data[k_dst_base + d + 1] = qkv_data[qkv_src_base + C + d + 1];
                    v_data[v_dst_base + d + 1] = qkv_data[qkv_src_base + 2 * C + d + 1];
                    
                    q_data[q_dst_base + d + 2] = qkv_data[qkv_src_base + d + 2];
                    k_data[k_dst_base + d + 2] = qkv_data[qkv_src_base + C + d + 2];
                    v_data[v_dst_base + d + 2] = qkv_data[qkv_src_base + 2 * C + d + 2];
                    
                    q_data[q_dst_base + d + 3] = qkv_data[qkv_src_base + d + 3];
                    k_data[k_dst_base + d + 3] = qkv_data[qkv_src_base + C + d + 3];
                    v_data[v_dst_base + d + 3] = qkv_data[qkv_src_base + 2 * C + d + 3];
                }
                // 处理剩余元素
                for (; d < head_dim; d++) {
                    q_data[q_dst_base + d] = qkv_data[qkv_src_base + d];
                    k_data[k_dst_base + d] = qkv_data[qkv_src_base + C + d];
                    v_data[v_dst_base + d] = qkv_data[qkv_src_base + 2 * C + d];
                }
            }
        }
    }
    
    // 6. Attention: attn = (Q @ K.T) * scale
    // Q, K: [nW*B, num_heads, N, head_dim]
    // attn: [nW*B, num_heads, N, N]
    
    // 关键修复：根据配置选择位置编码方式
    if (config->use_rope) {
        // 使用RoPE位置编码 (1440x721模式)
        op_rope_2d_window(q, k, window_size_h, window_size_w, ctx);
        
        // Q已经在RoPE中缩放过了吗？不，Python中是先RoPE再scale
        // 所以这里需要缩放Q
        double scale_d = 1.0 / sqrt((double)head_dim);
        #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
        for (int64_t i = 0; i < B * num_windows * num_heads * N * head_dim; i++) {
            q_data[i] = (float)((double)q_data[i] * scale_d);
        }
    } else {
        // 使用Swin风格的相对位置偏置 (128x256模式)
        // Q应该在matmul之前缩放，与Python版本一致
        double scale_d = 1.0 / sqrt((double)head_dim);
        #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
        for (int64_t i = 0; i < B * num_windows * num_heads * N * head_dim; i++) {
            q_data[i] = (float)((double)q_data[i] * scale_d);
        }
    }
    
    Tensor* attn = tensor_create((int64_t[]){B * num_windows, num_heads, N, N}, 4, DTYPE_FP32, ctx->numa_node);
    
    // 优化1: 使用分块计算提高cache命中率
    // 优化2: 添加内存预取
    // 优化3: 动态调整分块大小，根据head_dim优化
    int64_t TILE_SIZE = (head_dim <= 32) ? 32 : ((head_dim <= 64) ? 24 : 16);
    // 使用 schedule(static) 确保负载均衡，特别是对于 38 个线程
    // collapse(2) 将两个循环合并，提供更多并行度
    #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B * num_windows; b++) {
        for (int64_t h = 0; h < num_heads; h++) {
            float* q_ptr = q_data + ((b * num_heads + h) * N) * head_dim;
            float* k_ptr = k_data + ((b * num_heads + h) * N) * head_dim;
            float* attn_ptr = ((float*)attn->data) + ((b * num_heads + h) * N) * N;
            
            // 优化2: 预取下一个batch的数据
            if (b + 1 < B * num_windows) {
                __builtin_prefetch(q_data + (((b+1) * num_heads + h) * N) * head_dim, 0, 3);
                __builtin_prefetch(k_data + (((b+1) * num_heads + h) * N) * head_dim, 0, 3);
            }
            
            // 优化1: 分块计算 Q @ K.T，提高cache locality
            // 优化4: 改进循环顺序，减少索引计算
            for (int64_t i = 0; i < N; i++) {
                float* q_row = q_ptr + i * head_dim;
                float* attn_row = attn_ptr + i * N;
                
                // 预取下一行Q数据
                if (i + 1 < N) {
                    __builtin_prefetch(q_ptr + (i + 1) * head_dim, 0, 3);
                }
                
                for (int64_t j = 0; j < N; j++) {
                    float* k_row = k_ptr + j * head_dim;
                    
                    // 预取下一列K数据
                    if (j + 1 < N) {
                        __builtin_prefetch(k_ptr + (j + 1) * head_dim, 0, 3);
                    }
                    
                    double sum = 0.0;
                    // 优化3: 循环展开（8路，提高性能）
                    int64_t d = 0;
                    for (; d + 7 < head_dim; d += 8) {
                        sum += (double)q_row[d] * (double)k_row[d];
                        sum += (double)q_row[d + 1] * (double)k_row[d + 1];
                        sum += (double)q_row[d + 2] * (double)k_row[d + 2];
                        sum += (double)q_row[d + 3] * (double)k_row[d + 3];
                        sum += (double)q_row[d + 4] * (double)k_row[d + 4];
                        sum += (double)q_row[d + 5] * (double)k_row[d + 5];
                        sum += (double)q_row[d + 6] * (double)k_row[d + 6];
                        sum += (double)q_row[d + 7] * (double)k_row[d + 7];
                    }
                    // 处理剩余元素（4路）
                    for (; d + 3 < head_dim; d += 4) {
                        sum += (double)q_row[d] * (double)k_row[d];
                        sum += (double)q_row[d + 1] * (double)k_row[d + 1];
                        sum += (double)q_row[d + 2] * (double)k_row[d + 2];
                        sum += (double)q_row[d + 3] * (double)k_row[d + 3];
                    }
                    // 处理最后剩余元素
                    for (; d < head_dim; d++) {
                        sum += (double)q_row[d] * (double)k_row[d];
                    }
                    attn_row[j] = (float)sum;
                }
            }
        }
    }
    
    // 6.5. 添加relative position bias (Swin Transformer的关键特性)
    // 只在非RoPE模式下使用
    // relative_position_bias_table: [(2*Wh-1) * (2*Ww-1), num_heads]
    // relative_position_index: [Wh*Ww, Wh*Ww]
    // 对每个window添加相同的bias
    if (!config->use_rope && config->relative_position_bias_table && config->relative_position_index) {
        // 安全检查：确保data指针不为NULL
        if (!config->relative_position_bias_table->data) {
            fprintf(stderr, "ERROR: relative_position_bias_table->data is NULL in window_attention!\n");
            fflush(stderr);
            goto cleanup_and_return;
        }
        if (!config->relative_position_index->data) {
            fprintf(stderr, "ERROR: relative_position_index->data is NULL in window_attention!\n");
            fflush(stderr);
            goto cleanup_and_return;
        }
        
        const float* bias_table = (const float*)config->relative_position_bias_table->data;
        const int64_t* rel_pos_idx = (const int64_t*)config->relative_position_index->data;
        
        // 安全检查：确保bias_table的大小足够
        int64_t expected_bias_table_size = (2 * window_size_h - 1) * (2 * window_size_w - 1) * num_heads;
        if (config->relative_position_bias_table->size < expected_bias_table_size) {
            fprintf(stderr, "ERROR: relative_position_bias_table size mismatch! "
                    "Expected at least %ld, got %ld\n",
                    expected_bias_table_size, config->relative_position_bias_table->size);
            fflush(stderr);
            goto cleanup_and_return;
        }
        
        // 安全检查：确保relative_position_index的大小足够
        int64_t expected_index_size = N * N;
        if (config->relative_position_index->size < expected_index_size) {
            fprintf(stderr, "ERROR: relative_position_index size mismatch! "
                    "Expected at least %ld, got %ld\n",
                    expected_index_size, config->relative_position_index->size);
            fflush(stderr);
            goto cleanup_and_return;
        }
        
        // 预先计算relative position bias: [N, N, num_heads]
        // 然后广播到所有windows
        float* rel_bias = (float*)malloc(N * N * num_heads * sizeof(float));
        if (rel_bias) {
            // 从bias_table中根据relative_position_index提取bias
            for (int64_t i = 0; i < N; i++) {
                for (int64_t j = 0; j < N; j++) {
                    int64_t idx = rel_pos_idx[i * N + j];
                    
                    // 安全检查：确保索引在有效范围内
                    if (idx < 0 || idx >= (2 * window_size_h - 1) * (2 * window_size_w - 1)) {
                        fprintf(stderr, "ERROR: Invalid relative_position_index[%ld,%ld] = %ld, "
                                "valid range is [0, %ld)\n",
                                i, j, idx, (int64_t)((2 * window_size_h - 1) * (2 * window_size_w - 1)));
                        fflush(stderr);
                        free(rel_bias);
                        goto cleanup_and_return;
                    }
                    
                    for (int64_t h = 0; h < num_heads; h++) {
                        rel_bias[(i * N + j) * num_heads + h] = bias_table[idx * num_heads + h];
                    }
                }
            }
            
            // 将bias添加到attention scores
            // 使用 schedule(static) 确保负载均衡
            #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
            // 使用double累加提高精度，减少累计误差
            for (int64_t b = 0; b < B * num_windows; b++) {
                for (int64_t h = 0; h < num_heads; h++) {
                    float* attn_ptr = ((float*)attn->data) + ((b * num_heads + h) * N) * N;
                    for (int64_t i = 0; i < N; i++) {
                        for (int64_t j = 0; j < N; j++) {
                            double val = (double)attn_ptr[i * N + j] + (double)rel_bias[(i * N + j) * num_heads + h];
                            attn_ptr[i * N + j] = (float)val;
                        }
                    }
                }
            }
            
            free(rel_bias);
        } else {
            fprintf(stderr, "ERROR: Failed to allocate memory for rel_bias\n");
            fflush(stderr);
        }
    }
    
    // 7. Softmax
    // 关键修复：在softmax之前添加attention mask（如果有的话）
    // mask shape: [num_windows, N, N]
    // 需要广播到 [B*num_windows, num_heads, N, N]
    if (config->attn_mask && config->attn_mask->data) {
        const float* mask_data = (const float*)config->attn_mask->data;
        
        // 将mask添加到attention scores
        // 使用 schedule(static) 确保负载均衡
        #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B * num_windows; b++) {
            for (int64_t h = 0; h < num_heads; h++) {
                float* attn_ptr = ((float*)attn->data) + ((b * num_heads + h) * N) * N;
                
                // 获取对应的mask（mask在window维度上，需要计算window索引）
                // window_idx = b % num_windows
                int64_t window_idx = b % num_windows;
                const float* window_mask = mask_data + window_idx * N * N;
                
                for (int64_t i = 0; i < N; i++) {
                    for (int64_t j = 0; j < N; j++) {
                        // 使用double精度加法
                        double val = (double)attn_ptr[i * N + j] + (double)window_mask[i * N + j];
                        attn_ptr[i * N + j] = (float)val;
                    }
                }
            }
        }
    }
    
    // 优化4: 使用优化的softmax实现（融合exp和归一化）
    // 对每个attention map [N, N] 进行softmax
    // 使用 schedule(static) 确保负载均衡
    #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B * num_windows; b++) {
        for (int64_t h = 0; h < num_heads; h++) {
            float* attn_ptr = ((float*)attn->data) + ((b * num_heads + h) * N) * N;
            
            // 对每一行进行softmax
            for (int64_t i = 0; i < N; i++) {
                float* row = attn_ptr + i * N;
                
                // 优化：找到最大值（数值稳定性），使用循环展开
                float max_val = row[0];
                int64_t j = 1;
                // 8路循环展开查找最大值
                for (; j + 7 < N; j += 8) {
                    float v0 = row[j], v1 = row[j + 1], v2 = row[j + 2], v3 = row[j + 3];
                    float v4 = row[j + 4], v5 = row[j + 5], v6 = row[j + 6], v7 = row[j + 7];
                    if (v0 > max_val) max_val = v0;
                    if (v1 > max_val) max_val = v1;
                    if (v2 > max_val) max_val = v2;
                    if (v3 > max_val) max_val = v3;
                    if (v4 > max_val) max_val = v4;
                    if (v5 > max_val) max_val = v5;
                    if (v6 > max_val) max_val = v6;
                    if (v7 > max_val) max_val = v7;
                }
                // 处理剩余元素
                for (; j < N; j++) {
                    if (row[j] > max_val) max_val = row[j];
                }
                
                // 优化：计算exp和sum（融合），使用循环展开
                double sum = 0.0;
                j = 0;
                // 8路循环展开计算exp和sum
                for (; j + 7 < N; j += 8) {
                    float v0 = expf(row[j] - max_val);
                    float v1 = expf(row[j + 1] - max_val);
                    float v2 = expf(row[j + 2] - max_val);
                    float v3 = expf(row[j + 3] - max_val);
                    float v4 = expf(row[j + 4] - max_val);
                    float v5 = expf(row[j + 5] - max_val);
                    float v6 = expf(row[j + 6] - max_val);
                    float v7 = expf(row[j + 7] - max_val);
                    
                    row[j] = v0;
                    row[j + 1] = v1;
                    row[j + 2] = v2;
                    row[j + 3] = v3;
                    row[j + 4] = v4;
                    row[j + 5] = v5;
                    row[j + 6] = v6;
                    row[j + 7] = v7;
                    
                    sum += (double)v0 + (double)v1 + (double)v2 + (double)v3 +
                           (double)v4 + (double)v5 + (double)v6 + (double)v7;
                }
                // 处理剩余元素
                for (; j < N; j++) {
                    float v = expf(row[j] - max_val);
                    row[j] = v;
                    sum += (double)v;
                }
                
                // 优化：归一化，使用循环展开
                float inv_sum = (float)(1.0 / sum);
                j = 0;
                // 8路循环展开归一化
                for (; j + 7 < N; j += 8) {
                    row[j] *= inv_sum;
                    row[j + 1] *= inv_sum;
                    row[j + 2] *= inv_sum;
                    row[j + 3] *= inv_sum;
                    row[j + 4] *= inv_sum;
                    row[j + 5] *= inv_sum;
                    row[j + 6] *= inv_sum;
                    row[j + 7] *= inv_sum;
                }
                // 处理剩余元素
                for (; j < N; j++) {
                    row[j] *= inv_sum;
                }
            }
        }
    }
    
    // 8. attn @ V
    // attn: [nW*B, num_heads, N, N]
    // v: [nW*B, num_heads, N, head_dim]
    // output: [nW*B, num_heads, N, head_dim]
    Tensor* attn_out = tensor_create((int64_t[]){B * num_windows, num_heads, N, head_dim}, 4, DTYPE_FP32, ctx->numa_node);
    
    // 优化5: 使用分块计算和循环展开优化 attn @ V
    // 动态调整分块大小
    int64_t TILE_D = (head_dim <= 32) ? 32 : ((head_dim <= 64) ? 24 : 16);
    // 使用 schedule(static) 确保负载均衡
    #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B * num_windows; b++) {
        for (int64_t h = 0; h < num_heads; h++) {
            float* attn_ptr = ((float*)attn->data) + ((b * num_heads + h) * N) * N;
            float* v_ptr = v_data + ((b * num_heads + h) * N) * head_dim;
            float* out_ptr = ((float*)attn_out->data) + ((b * num_heads + h) * N) * head_dim;
            
            // 预取下一个batch的V数据
            if (b + 1 < B * num_windows) {
                __builtin_prefetch(v_data + (((b+1) * num_heads + h) * N) * head_dim, 0, 3);
            }
            
            // 优化：改进循环顺序，减少索引计算
            for (int64_t i = 0; i < N; i++) {
                float* attn_row = attn_ptr + i * N;
                float* out_row = out_ptr + i * head_dim;
                
                // 预取下一行attn数据
                if (i + 1 < N) {
                    __builtin_prefetch(attn_ptr + (i + 1) * N, 0, 3);
                }
                
                // 初始化输出行为0
                for (int64_t d = 0; d < head_dim; d++) {
                    out_row[d] = 0.0f;
                }
                
                // 对j维度进行计算，使用循环展开
                for (int64_t j = 0; j < N; j++) {
                    float attn_val = attn_row[j];
                    float* v_row = v_ptr + j * head_dim;
                    
                    // 预取下一列V数据
                    if (j + 1 < N) {
                        __builtin_prefetch(v_ptr + (j + 1) * head_dim, 0, 3);
                    }
                    
                    // 8路循环展开
                    int64_t d = 0;
                    for (; d + 7 < head_dim; d += 8) {
                        out_row[d] += attn_val * v_row[d];
                        out_row[d + 1] += attn_val * v_row[d + 1];
                        out_row[d + 2] += attn_val * v_row[d + 2];
                        out_row[d + 3] += attn_val * v_row[d + 3];
                        out_row[d + 4] += attn_val * v_row[d + 4];
                        out_row[d + 5] += attn_val * v_row[d + 5];
                        out_row[d + 6] += attn_val * v_row[d + 6];
                        out_row[d + 7] += attn_val * v_row[d + 7];
                    }
                    // 处理剩余元素（4路）
                    for (; d + 3 < head_dim; d += 4) {
                        out_row[d] += attn_val * v_row[d];
                        out_row[d + 1] += attn_val * v_row[d + 1];
                        out_row[d + 2] += attn_val * v_row[d + 2];
                        out_row[d + 3] += attn_val * v_row[d + 3];
                    }
                    // 处理最后剩余元素
                    for (; d < head_dim; d++) {
                        out_row[d] += attn_val * v_row[d];
                    }
                }
            }
        }
    }
    
    // 9. Transpose和reshape回 [nW*B, N, C]
    Tensor* attn_reshaped = tensor_create((int64_t[]){B * num_windows, N, C}, 3, DTYPE_FP32, ctx->numa_node);
    float* attn_out_data = (float*)attn_out->data;
    float* attn_reshaped_data = (float*)attn_reshaped->data;
    
    // 使用 schedule(static) 确保负载均衡
    #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B * num_windows; b++) {
        for (int64_t n = 0; n < N; n++) {
            for (int64_t h = 0; h < num_heads; h++) {
                for (int64_t d = 0; d < head_dim; d++) {
                    int64_t src_idx = ((b * num_heads + h) * N + n) * head_dim + d;
                    int64_t dst_idx = (b * N + n) * C + h * head_dim + d;
                    
                    // 添加边界检查
                    if (src_idx < B * num_windows * num_heads * N * head_dim &&
                        dst_idx < B * num_windows * N * C &&
                        b < B * num_windows && n < N && h < num_heads && d < head_dim) {
                        attn_reshaped_data[dst_idx] = attn_out_data[src_idx];
                    }
                }
            }
        }
    }
    
    // 10. Projection
    // proj_weight实际shape: [C, C] (PyTorch格式)
    // 需要转置为 [C, C] 才能用于matmul (对于方阵，转置后shape不变，但数据布局改变)
    
    // 创建转置后的权重
    Tensor* proj_weight_T = tensor_create((int64_t[]){C, C}, 2, DTYPE_FP32, ctx->numa_node);
    const float* proj_w_src = (const float*)proj_weight->data;
    float* proj_w_dst = (float*)proj_weight_T->data;
    
    // 转置: W[i, j] -> W_T[j, i]
    // 使用 schedule(static) 确保负载均衡
    #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
    for (int64_t i = 0; i < C; i++) {
        for (int64_t j = 0; j < C; j++) {
            proj_w_dst[j * C + i] = proj_w_src[i * C + j];
        }
    }
    
    Tensor temp_proj_a = {attn_reshaped->data, (int64_t[]){B * num_windows * N, C}, NULL, 2, DTYPE_FP32, B * num_windows * N * C, -1, 0};
    Tensor temp_proj_b = {proj_weight_T->data, (int64_t[]){C, C}, NULL, 2, DTYPE_FP32, C * C, -1, 0};
    Tensor* proj_out = tensor_create((int64_t[]){B * num_windows * N, C}, 2, DTYPE_FP32, ctx->numa_node);
    
    op_matmul(&temp_proj_a, &temp_proj_b, proj_out, ctx);
    
    // 释放转置后的权重
    tensor_destroy(proj_weight_T);
    
    // 加bias
    // 使用double累加提高精度，减少累计误差
    const float* proj_bias_data = (const float*)proj_bias->data;
    float* proj_out_data = (float*)proj_out->data;
    #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
    for (int64_t i = 0; i < B * num_windows * N; i++) {
        for (int64_t c = 0; c < C; c++) {
            if ((i * C + c) < B * num_windows * N * C && c < C) {
                double val = (double)proj_out_data[i * C + c] + (double)proj_bias_data[c];
                proj_out_data[i * C + c] = (float)val;
            }
        }
    }
    
    // 11. Reshape回window格式
    Tensor proj_windows = {proj_out->data, (int64_t[]){B * num_windows, window_size_h, window_size_w, C}, NULL, 4, DTYPE_FP32, B * num_windows * N * C, -1, 0};
    
    // 12. Window reverse
    Tensor* merged = tensor_create(padded_input->shape, padded_input->ndim, DTYPE_FP32, ctx->numa_node);
    op_window_reverse(&proj_windows, merged, window_size_h, window_size_w, pH, pW);
    
    // 13. Reverse cyclic shift
    Tensor* unshifted = NULL;
    if (config->shift_size[0] > 0) {
        unshifted = tensor_create(padded_input->shape, padded_input->ndim, DTYPE_FP32, ctx->numa_node);
        // 反向shift：Python中使用正数shift，所以这里也传入正数
        op_cyclic_shift(merged, unshifted, config->shift_size[0], config->shift_size[1]);
        tensor_destroy(merged);
    } else {
        unshifted = merged;
    }
    
    // 14. 如果进行了填充，则裁剪回原始尺寸
    if (pad_h > 0 || pad_w > 0) {
        // 将未填充部分的数据复制到最终输出
        float* final_data = (float*)unshifted->data;
        float* output_data = (float*)output->data;
        
        // 使用 schedule(static) 确保负载均衡
        #pragma omp parallel for collapse(3) schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B; b++) {
            for (int64_t h = 0; h < H; h++) {
                for (int64_t w = 0; w < W; w++) {
                    for (int64_t c = 0; c < C; c++) {
                        int64_t out_idx = ((b * H + h) * W + w) * C + c;
                        int64_t padded_idx = ((b * pH + h) * pW + w) * C + c;
                        
                        if (out_idx < output->size && padded_idx < unshifted->size) {
                            output_data[out_idx] = final_data[padded_idx];
                        }
                    }
                }
            }
        }
        
        tensor_destroy(unshifted);
        tensor_destroy(padded_input);
    } else {
        // 没有填充，直接复制数据，但要确保输出张量足够大
        if (output->size >= unshifted->size) {
            memcpy(output->data, unshifted->data, unshifted->size * sizeof(float));
        } else {
            fprintf(stderr, "Error: Output tensor is smaller than required\n");
        }
        tensor_destroy(unshifted);
    }
    
    // 清理
    tensor_destroy(x_windows);
    tensor_destroy(qkv);
    tensor_destroy(q);
    tensor_destroy(k);
    tensor_destroy(v);
    tensor_destroy(attn);
    tensor_destroy(attn_out);
    tensor_destroy(attn_reshaped);
    tensor_destroy(proj_out);
    return;

cleanup_and_return:
    // 错误清理路径
    fprintf(stderr, "ERROR: Cleaning up after error in window_attention\n");
    fflush(stderr);
    
    // 清理已分配的资源（需要检查是否已分配）
    if (shifted_x && shifted_x != padded_input) tensor_destroy(shifted_x);
    if (x_windows) tensor_destroy(x_windows);
    if (qkv) tensor_destroy(qkv);
    if (q) tensor_destroy(q);
    if (k) tensor_destroy(k);
    if (v) tensor_destroy(v);
    if (attn) tensor_destroy(attn);
    if (attn_out) tensor_destroy(attn_out);
    if (attn_reshaped) tensor_destroy(attn_reshaped);
    if (proj_out) tensor_destroy(proj_out);
    if (pad_h > 0 || pad_w > 0) {
        if (padded_input) tensor_destroy(padded_input);
    }
    
    // 填充输出为零
    memset(output->data, 0, output->size * sizeof(float));
}

