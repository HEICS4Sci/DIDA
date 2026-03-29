#include "operators.h"
#include "tensor.h"
#include "timing.h"
#include "arch_config.h"
#include "fengwu_mem.h"
#include <math.h>
#include <string.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include "fengwu_log.h"
typedef enum CBLAS_ORDER     {CblasRowMajor=101, CblasColMajor=102} CBLAS_ORDER;
typedef enum CBLAS_TRANSPOSE {CblasNoTrans=111, CblasTrans=112, CblasConjTrans=113, CblasConjNoTrans=114} CBLAS_TRANSPOSE;

// ==================== KSVML 向量数学库支持（920F平台 SVE） ====================
#if defined(ARCH_920F)
#include <arm_sve.h>
// 声明 KSVML 提供的 SVE 向量化 expf 函数（ARM Vector Function ABI）
extern svfloat32_t _ZGVsMxv_expf(svfloat32_t x, svbool_t pg);
#define USE_KSVML_EXPF 1
#else
#define USE_KSVML_EXPF 0
#endif

// ==================== BLAS 支持（920F/X86平台） ====================
#if defined(ARCH_920F) || defined(ARCH_X86)
// 使用 Fortran 风格的 sgemm_ 接口（与 gemm.c 一致）
extern void sgemm_(const char* transa, const char* transb,
                   const int* m, const int* n, const int* k,
                   const float* alpha, const float* a, const int* lda,
                   const float* b, const int* ldb,
                   const float* beta, float* c, const int* ldc);
#define USE_CBLAS_FOR_WINDOW_ATTENTION 1

// ==================== 混合精度 shgemm 支持 ====================
// cblas_shgemm: FP16 输入，FP32 输出的混合精度矩阵乘法
// 启用条件：定义 USE_FP16_GEMM 宏
#if defined(USE_FP16_GEMM)
// kblas 提供的混合精度 GEMM：A(FP16) * B(FP16) -> C(FP32)
extern void cblas_shgemm(const enum CBLAS_ORDER order, const enum CBLAS_TRANSPOSE transA,
                         const enum CBLAS_TRANSPOSE transB,
                         const int M, const int N, const int K,
                         const float alpha, const void* A, const int lda,
                         const void* B, const int ldb,
                         const float beta, float* C, const int ldc);
#define USE_SHGEMM 1
#else
#define USE_SHGEMM 0
#endif

#else
#define USE_CBLAS_FOR_WINDOW_ATTENTION 0
#define USE_SHGEMM 0
#endif

// ==================== sgemm_ 并行策略阈值 ====================
// 当单次 sgemm_ 调用的 M*N*K > 此阈值时，使用多线程并行分块；否则使用单线程调用
#define SGEMM_PARALLEL_THRESHOLD 1000000LL

// ==================== RoPE 2D 实现 ====================

// RoPE 2D位置编码 (与Python rope2实现一致)
// 输入: q/k shape [B*num_windows, num_heads, N, head_dim]
// 需要reshape到 [B*num_windows*num_heads, window_h, window_w, head_dim] 应用RoPE
void op_rope_2d_window(Tensor* q, Tensor* k, int32_t window_h, int32_t window_w, OpContext* ctx,
                       const float* pre_sin1, const float* pre_cos1,
                       const float* pre_sin2, const float* pre_cos2,
                       int32_t dim1_size_hint, int32_t dim2_size_hint) {
    int64_t B_nW = q->shape[0];  // B * num_windows
    int64_t num_heads = q->shape[1];
    int64_t N = q->shape[2];
    int64_t head_dim = q->shape[3];
    
    // 验证N = window_h * window_w
    if (N != window_h * window_w) {
        fengwu_eprintf( "ERROR: N (%ld) != window_h * window_w (%d * %d = %d)\n",
                N, window_h, window_w, window_h * window_w);
        return;
    }
    
    // 计算RoPE参数
    int32_t half_size = head_dim / 2;
    int32_t dim1_size = half_size / 2;
    int32_t dim2_size = half_size - dim1_size;
    
    // 使用预计算表或动态计算
    const float* sin1_f = pre_sin1;
    const float* cos1_f = pre_cos1;
    const float* sin2_f = pre_sin2;
    const float* cos2_f = pre_cos2;
    
    float* sin1_alloc = NULL;
    float* cos1_alloc = NULL;
    float* sin2_alloc = NULL;
    float* cos2_alloc = NULL;
    
    if (!sin1_f) {
        // 回退：动态计算（兼容旧调用路径）
        sin1_alloc = (float*)fengwu_malloc(window_h * window_w * dim1_size * sizeof(float));
        cos1_alloc = (float*)fengwu_malloc(window_h * window_w * dim1_size * sizeof(float));
        sin2_alloc = (float*)fengwu_malloc(window_h * window_w * dim2_size * sizeof(float));
        cos2_alloc = (float*)fengwu_malloc(window_h * window_w * dim2_size * sizeof(float));
        
        for (int32_t h = 0; h < window_h; h++) {
            for (int32_t w = 0; w < window_w; w++) {
                int32_t pos = h * window_w + w;
                for (int32_t d = 0; d < dim1_size; d++) {
                    double freq_seq = (double)d / (double)dim1_size;
                    double inv_freq = pow(10000.0, -freq_seq);
                    double angle = (double)h * inv_freq;
                    sin1_alloc[pos * dim1_size + d] = (float)sin(angle);
                    cos1_alloc[pos * dim1_size + d] = (float)cos(angle);
                }
                for (int32_t d = 0; d < dim2_size; d++) {
                    double freq_seq = (double)d / (double)dim2_size;
                    double inv_freq = pow(10000.0, -freq_seq);
                    double angle = (double)w * inv_freq;
                    sin2_alloc[pos * dim2_size + d] = (float)sin(angle);
                    cos2_alloc[pos * dim2_size + d] = (float)cos(angle);
                }
            }
        }
        sin1_f = sin1_alloc;
        cos1_f = cos1_alloc;
        sin2_f = sin2_alloc;
        cos2_f = cos2_alloc;
    }
    
    float* q_data = (float*)q->data;
    float* k_data = (float*)k->data;
    
    // In-place RoPE: 融合 part1+part3 和 part2+part4，避免 memcpy 整个 head_dim 向量
    // 向量布局: [x11(0..dim1-1) | x21(dim1..dim1+dim2-1) | x12(half..half+dim1-1) | x22(half+dim1..head_dim-1)]
    // Part1: out[d]        = x11[d]*c1 - x12[d]*s1    (读 slot 0 和 slot 2)
    // Part3: out[half+d]   = x12[d]*c1 + x11[d]*s1    (读 slot 2 和 slot 0)
    // → 融合: 只需 2 个 scalar 暂存 x11, x12，原地写回两个位置
    // Part2 和 Part4 同理，暂存 x21, x22
    
    #pragma omp parallel for collapse(3) schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B_nW; b++) {
        for (int64_t h_idx = 0; h_idx < num_heads; h_idx++) {
            for (int64_t n = 0; n < N; n++) {
                int32_t pos = (int32_t)n;
                
                float* q_ptr = q_data + ((b * num_heads + h_idx) * N + n) * head_dim;
                float* k_ptr = k_data + ((b * num_heads + h_idx) * N + n) * head_dim;
                
                const int32_t half = dim1_size + dim2_size;  // == half_size
                
                // 融合 Part1 + Part3: 处理 dim1 维度（slot 0 和 slot 2 互相依赖）
                for (int32_t d = 0; d < dim1_size; d++) {
                    float s1 = sin1_f[pos * dim1_size + d];
                    float c1 = cos1_f[pos * dim1_size + d];
                    
                    float q11 = q_ptr[d];
                    float q12 = q_ptr[half + d];
                    q_ptr[d]        = q11 * c1 - q12 * s1;
                    q_ptr[half + d] = q12 * c1 + q11 * s1;
                    
                    float k11 = k_ptr[d];
                    float k12 = k_ptr[half + d];
                    k_ptr[d]        = k11 * c1 - k12 * s1;
                    k_ptr[half + d] = k12 * c1 + k11 * s1;
                }
                
                // 融合 Part2 + Part4: 处理 dim2 维度（slot 1 和 slot 3 互相依赖）
                for (int32_t d = 0; d < dim2_size; d++) {
                    float s2 = sin2_f[pos * dim2_size + d];
                    float c2 = cos2_f[pos * dim2_size + d];
                    
                    float q21 = q_ptr[dim1_size + d];
                    float q22 = q_ptr[half + dim1_size + d];
                    q_ptr[dim1_size + d]        = q21 * c2 - q22 * s2;
                    q_ptr[half + dim1_size + d] = q22 * c2 + q21 * s2;
                    
                    float k21 = k_ptr[dim1_size + d];
                    float k22 = k_ptr[half + dim1_size + d];
                    k_ptr[dim1_size + d]        = k21 * c2 - k22 * s2;
                    k_ptr[half + dim1_size + d] = k22 * c2 + k21 * s2;
                }
            }
        }
    }
    
    if (sin1_alloc) fengwu_free(sin1_alloc);
    if (cos1_alloc) fengwu_free(cos1_alloc);
    if (sin2_alloc) fengwu_free(sin2_alloc);
    if (cos2_alloc) fengwu_free(cos2_alloc);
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
    
    // 优化: collapse(2)减少线程同步开销，内层循环保持串行以提高缓存局部性
    #pragma omp parallel for collapse(2) schedule(static)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t nh = 0; nh < num_h; nh++) {
            for (int64_t nw = 0; nw < num_w; nw++) {
                for (int64_t wh = 0; wh < window_h; wh++) {
                    // 计算输入输出基地址，内层ww循环连续访问
                    int64_t h = nh * window_h + wh;
                    int64_t in_base = ((b * H + h) * W + nw * window_w) * C;
                    int64_t out_base = (((b * num_h + nh) * num_w + nw) * window_h + wh) * window_w * C;
                    
                    // 整行拷贝，利用连续内存访问
                    memcpy(&out_data[out_base], &in_data[in_base], window_w * C * sizeof(float));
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
    
    // 优化: collapse(2)减少线程同步开销，内层循环保持串行以提高缓存局部性
    #pragma omp parallel for collapse(2) schedule(static)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t nh = 0; nh < num_h; nh++) {
            for (int64_t nw = 0; nw < num_w; nw++) {
                for (int64_t wh = 0; wh < window_h; wh++) {
                    // 计算输入输出基地址，内层ww循环连续访问
                    int64_t h = nh * window_h + wh;
                    int64_t in_base = (((b * num_h + nh) * num_w + nw) * window_h + wh) * window_w * C;
                    int64_t out_base = ((b * H + h) * W + nw * window_w) * C;
                    
                    // 整行拷贝，利用连续内存访问
                    memcpy(&out_data[out_base], &in_data[in_base], window_w * C * sizeof(float));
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
    
    // 优化: collapse(2)减少线程同步开销
    #pragma omp parallel for collapse(2) schedule(static)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t h = 0; h < H; h++) {
            // torch.roll(x, shifts=s) 表示 output[i] = input[i - s]
            // 所以 src_h = (h - shift_h + H) % H
            int64_t src_h = (h - shift_h + H) % H;
            
            for (int64_t w = 0; w < W; w++) {
                int64_t src_w = (w - shift_w + W) % W;
                
                int64_t src_idx = ((b * H + src_h) * W + src_w) * C;
                int64_t dst_idx = ((b * H + h) * W + w) * C;
                
                #pragma omp simd
                for (int64_t c = 0; c < C; c++) out_data[dst_idx + c] = in_data[src_idx + c];
            }
        }
    }
}

// Window Attention完整实现
void op_window_attention(const Tensor* input, const Tensor* qkv_weight, const Tensor* qkv_bias,
                         const Tensor* proj_weight, const Tensor* proj_bias,
                         Tensor* output, const WindowAttnConfig* config, OpContext* ctx,
                         Tensor** input_to_free) {
    TIMING_FUNC_START();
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
    // 预计算 Q 的缩放因子，将在 bias+transpose 步骤中融合应用
    float q_scale = 1.0f / sqrtf((float)head_dim);
    
    // 计算需要填充多少才能使H和W被window_size整除
    int64_t pad_h = (window_size_h - H % window_size_h) % window_size_h;
    int64_t pad_w = (window_size_w - W % window_size_w) % window_size_w;
    
    int64_t padded_H = H + pad_h;
    int64_t padded_W = W + pad_w;
    
    // 如果需要填充，创建一个填充后的张量
    Tensor* padded_input = NULL;
    TIMING_START("op_window_attention::padding");
    if (pad_h > 0 || pad_w > 0) {
        int64_t padded_shape[] = {B, padded_H, padded_W, C};
        padded_input = tensor_create_hbm(padded_shape, 4, DTYPE_FP32, ctx->numa_node);
        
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
    TIMING_END("op_window_attention::padding");
    
    // 使用填充后的尺寸
    int64_t pH = padded_H;
    int64_t pW = padded_W;

    // 保存 padded shape 到栈上，后续 window_reverse 创建 merged 时使用
    // 这样即使 padded_input 被提前释放，shape 信息仍然可用
    int64_t padded_shape_saved[4] = {B, pH, pW, C};
    
    // 验证输入参数（现在应该是可以整除的）
    if (pH % window_size_h != 0 || pW % window_size_w != 0) {
        fengwu_eprintf( "Error: After padding, H and W must be divisible by window_size\n");
        if (pad_h > 0 || pad_w > 0) {
            tensor_destroy(padded_input);
        }
        return;
    }
    
    // 1. Cyclic shift (如果需要) + 2. Window partition（融合优化）
    TIMING_START("op_window_attention::cyclic_shift");
    int64_t num_windows = (pH / window_size_h) * (pW / window_size_w);
    int64_t window_shape[] = {B * num_windows, window_size_h, window_size_w, C};
    Tensor* x_windows = tensor_create_hbm(window_shape, 4, DTYPE_FP32, ctx->numa_node);
    
    if (config->shift_size[0] > 0) {
        // 融合 cyclic_shift + window_partition：直接从 shifted 位置读取到 window 布局
        // cyclic_shift: src_h = (h + shift_h) % pH, src_w = (w + shift_w) % pW
        // window_partition: window_idx = (nh * num_w + nw), local = (wh, ww)
        const float* in_data = (const float*)padded_input->data;
        float* out_data = (float*)x_windows->data;
        int64_t num_h = pH / window_size_h;
        int64_t num_w = pW / window_size_w;
        int32_t shift_h = config->shift_size[0];
        int32_t shift_w = config->shift_size[1];
        
        #pragma omp parallel for collapse(2) schedule(static)
        for (int64_t b = 0; b < B; b++) {
            for (int64_t nh = 0; nh < num_h; nh++) {
                for (int64_t nw = 0; nw < num_w; nw++) {
                    for (int64_t wh = 0; wh < window_size_h; wh++) {
                        int64_t h = nh * window_size_h + wh;
                        // cyclic_shift with -shift_h: src_h = (h + shift_h) % pH
                        int64_t src_h = (h + shift_h) % pH;
                        int64_t src_w_base = nw * window_size_w;
                        
                        int64_t out_base = (((b * num_h + nh) * num_w + nw) * window_size_h + wh) * window_size_w * C;
                        
                        // 如果 shift_w 对齐到 window 边界，整行连续拷贝
                        // 否则逐列处理
                        for (int64_t ww = 0; ww < window_size_w; ww++) {
                            int64_t w = src_w_base + ww;
                            int64_t src_w = (w + shift_w) % pW;
                            int64_t src_idx = ((b * pH + src_h) * pW + src_w) * C;
                            int64_t dst_idx = out_base + ww * C;
                            #pragma omp simd
                            for (int64_t c = 0; c < C; c++) out_data[dst_idx + c] = in_data[src_idx + c];
                        }
                    }
                }
            }
        }
    } else {
        // 无 shift，直接 window_partition
        op_window_partition(padded_input, x_windows, window_size_h, window_size_w);
    }
    TIMING_END("op_window_attention::cyclic_shift");

    // input 在 window partition 完成后不再被读取，立即释放以降低峰值内存
    // padded_input->shape 已保存到 padded_shape_saved，释放后仍可使用
    if (input_to_free && *input_to_free) {
        tensor_destroy(*input_to_free);
        *input_to_free = NULL;
        // 无 padding 时 padded_input == input，释放后置 NULL 防悬空
        if (pad_h == 0 && pad_w == 0) {
            padded_input = NULL;
        }
    }
    
    // 3. Reshape为 [nW*B, N, C], N = window_size_h * window_size_w
    int64_t N = window_size_h * window_size_w;
    int64_t reshape_shape[] = {B * num_windows, N, C};
    Tensor x_reshaped = {x_windows->data, reshape_shape, NULL, 3, DTYPE_FP32, B * num_windows * N * C, -1, 0};
    
    // 4. QKV projection
    // qkv_weight: [3*C, C], qkv_bias: [3*C]
    TIMING_START("op_window_attention::qkv_projection");
    
    // 直接分配 Q, K, V 目标 tensor: [nW*B, num_heads, N, head_dim]
    Tensor* q = tensor_create_hbm((int64_t[]){B * num_windows, num_heads, N, head_dim}, 4, DTYPE_FP32, ctx->numa_node);
    Tensor* k = tensor_create_hbm((int64_t[]){B * num_windows, num_heads, N, head_dim}, 4, DTYPE_FP32, ctx->numa_node);
    Tensor* v = tensor_create_hbm((int64_t[]){B * num_windows, num_heads, N, head_dim}, 4, DTYPE_FP32, ctx->numa_node);
    
    float* q_data = (float*)q->data;
    float* k_data = (float*)k->data;
    float* v_data = (float*)v->data;
    
    // qkv_weight: [3C, C] (PyTorch格式), 拆分为 Wq[0:C,:], Wk[C:2C,:], Wv[2C:3C,:]
    // qkv_bias: [3C], 拆分为 bq[0:C], bk[C:2C], bv[2C:3C]
    // USE_FP16_GEMM 模式下 qkv_weight FP32 已被释放，仅在非 FP16 路径下解引用
#if !USE_SHGEMM
    const float* qkv_w_data = (const float*)qkv_weight->data;
#else
    const float* qkv_w_data = NULL;  // FP16 路径不使用，fallback 时按需获取
#endif
    const float* bias_data = (const float*)qkv_bias->data;
    const float* x_data = (const float*)x_reshaped.data;
    
    const float* w_ptrs[3] = { qkv_w_data, qkv_w_data ? qkv_w_data + C * C : NULL, qkv_w_data ? qkv_w_data + 2 * C * C : NULL };
    const float* b_ptrs[3] = { bias_data, bias_data + C, bias_data + 2 * C };
    float* out_ptrs[3] = { q_data, k_data, v_data };
    
    int64_t M_total = B * num_windows * N;
    
    // shared_fp16_buf: QKV 投影和 proj 投影共用同一块 FP16 激活缓冲区，避免两次 malloc/free
    // 大小为 M_total * C * sizeof(fp16)，在 QKV 投影时分配，proj 投影时复用，函数末尾释放
    void* shared_fp16_buf = NULL;
    
    // 分配一个可复用的临时缓冲区 [M_total, C]，用于 gemm 输出
    float* proj_tmp = (float*)fengwu_malloc_hbm(M_total * C * sizeof(float));
    
#if USE_CBLAS_FOR_WINDOW_ATTENTION && defined(MTO1)

#if USE_SHGEMM
    // ==================== 混合精度 shgemm 路径 ====================
    // 使用 FP16 权重和 FP16 激活值，FP32 输出
    // 条件：有 FP16 权重 且 矩阵规模足够大（mnk > SGEMM_PARALLEL_THRESHOLD）
    int64_t qkv_mnk = (int64_t)M_total * C * C;
    if (config->qkv_weight_fp16) {
        // 将激活值转换为 FP16（使用 HBM 以加速访问）
        // shared_fp16_buf 在此分配，QKV 和 proj 两处复用，函数末尾统一释放
        void* x_fp16 = alloc_and_convert_fp32_to_fp16(x_data, M_total * C, ctx->use_hbm);
        if (!x_fp16) {
            fengwu_eprintf("ERROR: Failed to allocate FP16 buffer for x_data in QKV projection\n");
            // 回退到 sgemm 路径
            goto qkv_sgemm_fallback;
        }
        // 保存指针供 proj 投影复用
        shared_fp16_buf = x_fp16;
        
        // FP16 权重指针（已在模型加载时转换）
        const void* qkv_w_fp16 = config->qkv_weight_fp16;
        const void* w_ptrs_fp16[3] = {
            qkv_w_fp16,
            (const char*)qkv_w_fp16 + C * C * sizeof(uint16_t),
            (const char*)qkv_w_fp16 + 2 * C * C * sizeof(uint16_t)
        };
        
        int M_i = (int)M_total;
        int K_i = (int)C;
        int N_i = (int)C;
        float alpha_val = 1.0f;
        float beta_val = 0.0f;
        
        for (int qkv_idx = 0; qkv_idx < 3; qkv_idx++) {
            const void* w_ptr_fp16 = w_ptrs_fp16[qkv_idx];
            const float* b_ptr = b_ptrs[qkv_idx];
            float* dst_data = out_ptrs[qkv_idx];
            
            // cblas_shgemm: 行主序 proj_tmp[M,C] = x_fp16[M,C] * w_ptr_fp16[C,C]^T
            // 根据矩阵规模选择单线程或多线程并行策略
            int64_t mnk = (int64_t)M_i * N_i * K_i;
            if (mnk > SGEMM_PARALLEL_THRESHOLD) {
                // 大矩阵：沿 M 维度分块并行
                int max_th = omp_get_max_threads();
                if (max_th <= 0) max_th = 8;

                // 高瘦矩阵：M 很小但 N 很大时，沿 N（列）维度分块
                // C[M,N] = A[M,K] * W[N,K]^T，沿 N 分块：取 W 的行子集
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
                            // W[N,K] 行主序，取行 my_start 开始的 my_cols 行
                            const void* w_chunk = (const char*)w_ptr_fp16 + (int64_t)my_start * K_i * sizeof(uint16_t);
                            float* c_chunk = proj_tmp + my_start;  // C 列偏移，ldc 仍为 N_i
                            cblas_shgemm(CblasRowMajor, CblasNoTrans, CblasTrans,
                                         M_i, my_cols, K_i,
                                         alpha_val, x_fp16, K_i,
                                         w_chunk, K_i,
                                         beta_val, c_chunk, N_i);
                        }
                    }
                } else {
                    #pragma omp parallel num_threads(max_th)
                    {
                        int tid = omp_get_thread_num();
                        int nthreads = omp_get_num_threads();
                        int rows_per_thread = M_i / nthreads;
                        int remainder = M_i % nthreads;
                        int my_start = tid * rows_per_thread + (tid < remainder ? tid : remainder);
                        int my_rows = rows_per_thread + (tid < remainder ? 1 : 0);
                        
                        if (my_rows > 0) {
                            const void* a_chunk = (const char*)x_fp16 + (int64_t)my_start * K_i * sizeof(uint16_t);
                            float* c_chunk = proj_tmp + (int64_t)my_start * N_i;
                            cblas_shgemm(CblasRowMajor, CblasNoTrans, CblasTrans,
                                         my_rows, N_i, K_i,
                                         alpha_val, a_chunk, K_i,
                                         w_ptr_fp16, K_i,
                                         beta_val, c_chunk, N_i);
                        }
                    }
                }
            } else {
                // 小矩阵：单线程调用，避免多线程开销
                cblas_shgemm(CblasRowMajor, CblasNoTrans, CblasTrans,
                             M_i, N_i, K_i,
                             alpha_val, x_fp16, K_i,
                             w_ptr_fp16, K_i,
                             beta_val, proj_tmp, N_i);
            }
            
            // 融合 bias + transpose (+ Q scale): proj_tmp[nW*B, N, C] → dst[nW*B, num_heads, N, head_dim]
            float bt_scale = (qkv_idx == 0) ? q_scale : 1.0f;
            #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
            for (int64_t b = 0; b < B * num_windows; b++) {
                for (int64_t h = 0; h < num_heads; h++) {
                    for (int64_t n = 0; n < N; n++) {
                        int64_t src_base = (b * N + n) * C + h * head_dim;
                        int64_t dst_base = ((b * num_heads + h) * N + n) * head_dim;
                        for (int64_t d = 0; d < head_dim; d++) {
                            dst_data[dst_base + d] = (proj_tmp[src_base + d] + b_ptr[h * head_dim + d]) * bt_scale;
                        }
                    }
                }
            }
        }
        
        // 不在此处释放 x_fp16，由 shared_fp16_buf 统一管理，proj 投影复用后释放
    } else {
qkv_sgemm_fallback:
#endif // USE_SHGEMM

    // ==================== 原始 sgemm 路径 ====================
    // USE_FP16_GEMM 模式下理论上不应走到此处（矩阵规模远超阈值）
    // 若确实触发，从 FP32 权重获取数据（需确保 qkv_weight 未被释放）
#if USE_SHGEMM
    if (!qkv_weight || !qkv_weight->data) {
        fengwu_eprintf("ERROR: qkv_weight FP32 not available for fallback (already freed?)\n");
        goto cleanup_and_return;
    }
    const float* qkv_w_data_sgemm = (const float*)qkv_weight->data;
    const float* w_ptrs_sgemm[3] = {
        qkv_w_data_sgemm,
        qkv_w_data_sgemm + C * C,
        qkv_w_data_sgemm + 2 * C * C
    };
    #define w_ptrs w_ptrs_sgemm
#endif
    {
    int M_i = (int)M_total;
    int K_i = (int)C;
    int N_i = (int)C;  // 每次投影输出维度为 C（不再是 3C）
    float alpha_val = 1.0f;
    float beta_val = 0.0f;
    
    for (int qkv_idx = 0; qkv_idx < 3; qkv_idx++) {
        const float* w_ptr = w_ptrs[qkv_idx];
        const float* b_ptr = b_ptrs[qkv_idx];
        float* dst_data = out_ptrs[qkv_idx];
        
        // sgemm_: 行主序 proj_tmp[M,C] = x_data[M,C] * w_ptr[C,C]^T
        // 等价于列主序 sgemm_('T', 'N', C, M, C, alpha, W, C, X, C, beta, out, C)
        int64_t mnk = (int64_t)M_i * N_i * K_i;
        if (mnk > SGEMM_PARALLEL_THRESHOLD) {
            int max_th = omp_get_max_threads();
            if (max_th <= 0) max_th = 8;

            // 高瘦矩阵：M 很小但 N 很大时，沿 N（列）维度分块
            // 列主序: sgemm_('T','N', N, M, K, alpha, W, K, X, K, beta, C, N)
            // 沿 N 分块: sgemm_('T','N', my_cols, M, K, alpha, W+col_start*K, K, X, K, beta, C+col_start, N)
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
                        // W[N,K] 行主序 = W[K,N] 列主序(lda=K)，取列 my_start 开始的 my_cols 列
                        const float* w_chunk = w_ptr + (int64_t)my_start * K_i;
                        float* c_chunk = proj_tmp + my_start;  // C 列偏移，ldc 仍为 N_i
                        char transa = 'T';
                        char transb = 'N';
                        sgemm_(&transa, &transb, &my_cols, &M_i, &K_i,
                               &alpha_val, w_chunk, &K_i,
                               x_data, &K_i,
                               &beta_val, c_chunk, &N_i);
                    }
                }
            } else {
                #pragma omp parallel num_threads(max_th)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int rows_per_thread = M_i / nthreads;
                    int remainder = M_i % nthreads;
                    int my_start = tid * rows_per_thread + (tid < remainder ? tid : remainder);
                    int my_rows = rows_per_thread + (tid < remainder ? 1 : 0);
                    
                    if (my_rows > 0) {
                        const float* a_chunk = x_data + (int64_t)my_start * K_i;
                        float* c_chunk = proj_tmp + (int64_t)my_start * N_i;
                        char transa = 'T';
                        char transb = 'N';
                        sgemm_(&transa, &transb, &N_i, &my_rows, &K_i,
                               &alpha_val, w_ptr, &K_i,
                               a_chunk, &K_i,
                               &beta_val, c_chunk, &N_i);
                    }
                }
            }
        } else {
            char transa = 'T';
            char transb = 'N';
            sgemm_(&transa, &transb, &N_i, &M_i, &K_i,
                   &alpha_val, w_ptr, &K_i,
                   x_data, &K_i,
                   &beta_val, proj_tmp, &N_i);
        }
        
        // 融合 bias + transpose (+ Q scale): proj_tmp[nW*B, N, C] → dst[nW*B, num_heads, N, head_dim]
        // proj_tmp 布局: [b][n][h*head_dim + d]
        // dst 布局:      [b][h][n][d]
        float bt_scale = (qkv_idx == 0) ? q_scale : 1.0f;
        #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B * num_windows; b++) {
            for (int64_t h = 0; h < num_heads; h++) {
                for (int64_t n = 0; n < N; n++) {
                    int64_t src_base = (b * N + n) * C + h * head_dim;
                    int64_t dst_base = ((b * num_heads + h) * N + n) * head_dim;
                    for (int64_t d = 0; d < head_dim; d++) {
                        dst_data[dst_base + d] = (proj_tmp[src_base + d] + b_ptr[h * head_dim + d]) * bt_scale;
                    }
                }
            }
        }
    }
    }
#if USE_SHGEMM
    } // end of shgemm else branch (sgemm fallback)
    #undef w_ptrs
#endif
#else
    // SW平台：使用 op_matmul + 转置权重
    {
    for (int qkv_idx = 0; qkv_idx < 3; qkv_idx++) {
        const float* w_ptr = w_ptrs[qkv_idx];
        const float* b_ptr = b_ptrs[qkv_idx];
        float* dst_data = out_ptrs[qkv_idx];
        
        // 转置权重: W[C, C] -> W_T[C, C]
        float* w_T = (float*)fengwu_malloc(C * C * sizeof(float));
        #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
        for (int64_t i = 0; i < C; i++) {
            for (int64_t j = 0; j < C; j++) {
                w_T[j * C + i] = w_ptr[i * C + j];
            }
        }
        
        int64_t matmul_shape_a[] = {M_total, C};
        int64_t matmul_shape_b[] = {C, C};
        int64_t matmul_shape_c[] = {M_total, C};
        
        Tensor temp_a = {(void*)x_reshaped.data, matmul_shape_a, NULL, 2, DTYPE_FP32, M_total * C, -1, 0};
        Tensor temp_b = {w_T, matmul_shape_b, NULL, 2, DTYPE_FP32, C * C, -1, 0};
        Tensor temp_c = {proj_tmp, matmul_shape_c, NULL, 2, DTYPE_FP32, M_total * C, -1, 0};
        
        op_matmul(&temp_a, &temp_b, &temp_c, ctx);
        fengwu_free(w_T);
        
        // 融合 bias + transpose (+ Q scale)
        float bt_scale = (qkv_idx == 0) ? q_scale : 1.0f;
        #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B * num_windows; b++) {
            for (int64_t h = 0; h < num_heads; h++) {
                for (int64_t n = 0; n < N; n++) {
                    int64_t src_base = (b * N + n) * C + h * head_dim;
                    int64_t dst_base = ((b * num_heads + h) * N + n) * head_dim;
                    for (int64_t d = 0; d < head_dim; d++) {
                        dst_data[dst_base + d] = (proj_tmp[src_base + d] + b_ptr[h * head_dim + d]) * bt_scale;
                    }
                }
            }
        }
    }
    }
#endif
    
    fengwu_free(proj_tmp);
    proj_tmp = NULL;
    TIMING_END("op_window_attention::qkv_projection");
    
    // P1优化：x_windows在QKV projection完成后不再需要，提前释放
    tensor_destroy(x_windows);
    x_windows = NULL;
    
    // shifted_x 不再单独分配（已融合到 window_partition），无需释放
    
    // 6. Attention: attn = (Q @ K.T) * scale
    TIMING_START("op_window_attention::rope_or_scale");
    // Q, K: [nW*B, num_heads, N, head_dim]
    // attn: [nW*B, num_heads, N, N]
    
    // 关键修复：根据配置选择位置编码方式
    if (config->use_rope) {
        // 使用RoPE位置编码 (1440x721模式)
        op_rope_2d_window(q, k, window_size_h, window_size_w, ctx,
                          config->rope_sin1, config->rope_cos1,
                          config->rope_sin2, config->rope_cos2,
                          config->rope_dim1_size, config->rope_dim2_size);
    }
    // Q scale 已融合到 QKV projection 的 bias+transpose 步骤中，无需独立缩放
    TIMING_END("op_window_attention::rope_or_scale");
    
    // 分块计算 Attention（按 head 分块，降低峰值内存）
    // 原来一次性分配 attn[nW*B, num_heads, N, N]，对大窗口（如 lg_net stage0）约 6.3GB
    // 现在每次只分配单个 head 的 attn_1h[nW*B, 1, N, N] ≈ 1/num_heads，计算完即释放
    // 优化：attn_out 直接使用 [nW*B, N, C] 布局，attn@V 输出时用 ldc=C 的 strided write，
    //       消除后续 reshape_transpose 步骤（省去一次全量数据搬运 + 一次 tensor 分配）
    Tensor* attn_out = tensor_create_hbm((int64_t[]){B * num_windows, N, C}, 3, DTYPE_FP32, ctx->numa_node);
    Tensor* attn_1h  = tensor_create_hbm((int64_t[]){B * num_windows, N, N}, 3, DTYPE_FP32, ctx->numa_node);

    // 预先提取 relative position bias（所有 head 共用同一套 index，只算一次）
    float* rel_bias_all = NULL;  // shape [num_heads, N, N]，按 head 主序存储
    if (!config->use_rope && config->relative_position_bias_table && config->relative_position_index
        && config->relative_position_bias_table->data && config->relative_position_index->data) {
        const float*   bias_table  = (const float*)config->relative_position_bias_table->data;
        const int64_t* rel_pos_idx = (const int64_t*)config->relative_position_index->data;
        rel_bias_all = (float*)fengwu_malloc((size_t)num_heads * N * N * sizeof(float));
        if (rel_bias_all) {
            #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
            for (int64_t i = 0; i < N; i++) {
                for (int64_t j = 0; j < N; j++) {
                    int64_t idx = rel_pos_idx[i * N + j];
                    for (int64_t h = 0; h < num_heads; h++) {
                        rel_bias_all[h * N * N + i * N + j] = bias_table[idx * num_heads + h];
                    }
                }
            }
        }
    }

    TIMING_START("op_window_attention::qk_matmul");
    // 按 head 逐个计算：QK matmul → bias/mask → softmax → attn@V
    for (int64_t cur_h = 0; cur_h < num_heads; cur_h++) {
    float* attn_1h_data = (float*)attn_1h->data;
    // --- QK matmul for head cur_h ---
    // attn_1h[nW*B, N, N] = Q[:,cur_h,:,:] @ K[:,cur_h,:,:]^T
    
#if USE_CBLAS_FOR_WINDOW_ATTENTION && defined(MTO2)
    // 分块 QK matmul：只计算 head cur_h
    {
    int N_i = (int)N;
    int head_dim_i = (int)head_dim;
    float alpha_qk = 1.0f;
    float beta_qk  = 0.0f;
    int64_t qk_mnk = (int64_t)N_i * N_i * head_dim_i;
    if (qk_mnk > SGEMM_PARALLEL_THRESHOLD) {
        for (int64_t b = 0; b < B * num_windows; b++) {
            const float* q_ptr   = q_data + ((b * num_heads + cur_h) * N) * head_dim;
            const float* k_ptr   = k_data + ((b * num_heads + cur_h) * N) * head_dim;
            float*       attn_ptr = attn_1h_data + b * N * N;
            int max_th_qk = omp_get_max_threads();
            if (max_th_qk <= 0) max_th_qk = 8;
                // 默认：沿 n（Q 的行）分块
                #pragma omp parallel num_threads(max_th_qk)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int rows_per_thread = N_i / nthreads;
                    int remainder = N_i % nthreads;
                    int my_start = tid * rows_per_thread + (tid < remainder ? tid : remainder);
                    int my_rows  = rows_per_thread + (tid < remainder ? 1 : 0);
                    if (my_rows > 0) {
                        const float* q_chunk   = q_ptr   + (int64_t)my_start * head_dim_i;
                        float*       attn_chunk = attn_ptr + (int64_t)my_start * N_i;
                        char transa = 'T', transb = 'N';
                        sgemm_(&transa, &transb, &N_i, &my_rows, &head_dim_i,
                               &alpha_qk, k_ptr, &head_dim_i,
                               q_chunk, &head_dim_i,
                               &beta_qk, attn_chunk, &N_i);
                    }
                }
        }
    } else {
        #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B * num_windows; b++) {
            const float* q_ptr   = q_data + ((b * num_heads + cur_h) * N) * head_dim;
            const float* k_ptr   = k_data + ((b * num_heads + cur_h) * N) * head_dim;
            float*       attn_ptr = attn_1h_data + b * N * N;
            char transa = 'T', transb = 'N';
            sgemm_(&transa, &transb, &N_i, &N_i, &head_dim_i,
                   &alpha_qk, k_ptr, &head_dim_i,
                   q_ptr, &head_dim_i,
                   &beta_qk, attn_ptr, &N_i);
        }
    }
    }
#else
    // SW平台：分块 QK matmul，只计算 head cur_h
    {
    int64_t TILE_SIZE = (head_dim <= 32) ? 32 : ((head_dim <= 64) ? 24 : 16);
    (void)TILE_SIZE;
    #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B * num_windows; b++) {
        float* q_ptr   = q_data + ((b * num_heads + cur_h) * N) * head_dim;
        float* k_ptr   = k_data + ((b * num_heads + cur_h) * N) * head_dim;
        float* attn_ptr = attn_1h_data + b * N * N;
        for (int64_t i = 0; i < N; i++) {
            float* q_row   = q_ptr   + i * head_dim;
            float* attn_row = attn_ptr + i * N;
            for (int64_t j = 0; j < N; j++) {
                float* k_row = k_ptr + j * head_dim;
                double sum = 0.0;
                int64_t d = 0;
                for (; d + 7 < head_dim; d += 8) {
                    sum += (double)q_row[d]   * (double)k_row[d];
                    sum += (double)q_row[d+1] * (double)k_row[d+1];
                    sum += (double)q_row[d+2] * (double)k_row[d+2];
                    sum += (double)q_row[d+3] * (double)k_row[d+3];
                    sum += (double)q_row[d+4] * (double)k_row[d+4];
                    sum += (double)q_row[d+5] * (double)k_row[d+5];
                    sum += (double)q_row[d+6] * (double)k_row[d+6];
                    sum += (double)q_row[d+7] * (double)k_row[d+7];
                }
                for (; d + 3 < head_dim; d += 4) {
                    sum += (double)q_row[d]   * (double)k_row[d];
                    sum += (double)q_row[d+1] * (double)k_row[d+1];
                    sum += (double)q_row[d+2] * (double)k_row[d+2];
                    sum += (double)q_row[d+3] * (double)k_row[d+3];
                }
                for (; d < head_dim; d++) {
                    sum += (double)q_row[d] * (double)k_row[d];
                }
                attn_row[j] = (float)sum;
            }
        }
    }
    }
#endif
    TIMING_END("op_window_attention::qk_matmul");

    // --- 6.5. relative position bias for head cur_h ---
    TIMING_START("op_window_attention::relative_position_bias");
    if (rel_bias_all) {
        const float* h_bias = rel_bias_all + cur_h * N * N;
        #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B * num_windows; b++) {
            float* attn_ptr = attn_1h_data + b * N * N;
            for (int64_t ij = 0; ij < N * N; ij++) {
                attn_ptr[ij] += h_bias[ij];
            }
        }
    }
    TIMING_END("op_window_attention::relative_position_bias");

    // --- attention mask for head cur_h ---
    TIMING_START("op_window_attention::attention_mask");
    if (config->attn_mask && config->attn_mask->data) {
        const float* mask_data = (const float*)config->attn_mask->data;
        #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B * num_windows; b++) {
            float* attn_ptr = attn_1h_data + b * N * N;
            int64_t window_idx = b % num_windows;
            const float* window_mask = mask_data + window_idx * N * N;
            for (int64_t ij = 0; ij < N * N; ij++) {
                attn_ptr[ij] += window_mask[ij];
            }
        }
    }
    TIMING_END("op_window_attention::attention_mask");

    // --- softmax for head cur_h: attn_1h [nW*B, N, N] ---
    TIMING_START("op_window_attention::softmax");
    {
        int64_t outer_1h = B * num_windows * N;
        int64_t softmax_shape[] = {outer_1h, N};
        Tensor attn_1h_2d = {attn_1h->data, softmax_shape, NULL, 2, DTYPE_FP32, outer_1h * N, -1, 0};
        op_softmax(&attn_1h_2d, &attn_1h_2d, 1, ctx);
    }
    TIMING_END("op_window_attention::softmax");

    // --- attn_1h @ V for head cur_h → write into attn_out[:,cur_h,:,:] ---
    TIMING_START("op_window_attention::attn_v_matmul");
    
#if USE_CBLAS_FOR_WINDOW_ATTENTION && defined(MTO3)
    // 分块 attn@V：只计算 head cur_h
    // 优化：直接写入 [nW*B, N, C] 布局，用 ldc=C 实现 strided write，
    //       消除后续 reshape_transpose（省去全量数据搬运 + tensor 分配）
    // V 布局: [nW*B, num_heads, N, head_dim]，连续 stride = head_dim
    // 输出布局: [nW*B, N, C]，每行 C 元素，head cur_h 写入偏移 cur_h*head_dim
    // sgemm: C_out[N, head_dim] = attn[N, N] * V[N, head_dim]
    //   列主序: sgemm('N','N', head_dim, N, N, ..., V, head_dim, attn, N, ..., out, C)
    //   ldc=C 使得每行输出间隔 C 个 float，head_dim 个元素写入 [cur_h*head_dim .. cur_h*head_dim+head_dim-1]
    {
    int N_av = (int)N;
    int head_dim_av = (int)head_dim;
    int C_av = (int)C;
    float alpha_av = 1.0f;
    float beta_av  = 0.0f;
    int64_t av_mnk = (int64_t)head_dim_av * N_av * N_av;
    if (av_mnk > SGEMM_PARALLEL_THRESHOLD) {
        for (int64_t b = 0; b < B * num_windows; b++) {
            const float* attn_ptr = attn_1h_data + b * N * N;
            const float* v_ptr    = v_data + ((b * num_heads + cur_h) * N) * head_dim;
            // 直接写入 [nW*B, N, C] 布局：base = b*N*C，列偏移 = cur_h*head_dim
            float*       out_ptr  = ((float*)attn_out->data) + b * N * C + cur_h * head_dim;
            int max_th_av = omp_get_max_threads();
            if (max_th_av <= 0) max_th_av = 8;

                // 默认：沿 n（attn 的行）分块
                #pragma omp parallel num_threads(max_th_av)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int rows_per_thread = N_av / nthreads;
                    int remainder = N_av % nthreads;
                    int my_start = tid * rows_per_thread + (tid < remainder ? tid : remainder);
                    int my_rows  = rows_per_thread + (tid < remainder ? 1 : 0);
                    if (my_rows > 0) {
                        const float* attn_chunk = attn_ptr + (int64_t)my_start * N_av;
                        float*       out_chunk  = out_ptr  + (int64_t)my_start * C_av;
                        char transa = 'N', transb = 'N';
                        sgemm_(&transa, &transb, &head_dim_av, &my_rows, &N_av,
                               &alpha_av, v_ptr, &head_dim_av,
                               attn_chunk, &N_av,
                               &beta_av, out_chunk, &C_av);
                    }
                }
        }
    } else {
        #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B * num_windows; b++) {
            const float* attn_ptr = attn_1h_data + b * N * N;
            const float* v_ptr    = v_data + ((b * num_heads + cur_h) * N) * head_dim;
            float*       out_ptr  = ((float*)attn_out->data) + b * N * C + cur_h * head_dim;
            char transa = 'N', transb = 'N';
            sgemm_(&transa, &transb, &head_dim_av, &N_av, &N_av,
                   &alpha_av, v_ptr, &head_dim_av,
                   attn_ptr, &N_av,
                   &beta_av, out_ptr, &C_av);
        }
    }
    }
#else
    // SW平台：分块 attn@V，只计算 head cur_h
    // 优化：直接写入 [nW*B, N, C] 布局，消除后续 reshape_transpose
    {
    int64_t TILE_D = (head_dim <= 32) ? 32 : ((head_dim <= 64) ? 24 : 16);
    (void)TILE_D;
    #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B * num_windows; b++) {
        float* attn_ptr = attn_1h_data + b * N * N;
        float* v_ptr    = v_data + ((b * num_heads + cur_h) * N) * head_dim;
        // 直接写入 [nW*B, N, C] 布局
        float* out_base = ((float*)attn_out->data) + b * N * C + cur_h * head_dim;
        for (int64_t i = 0; i < N; i++) {
            float* attn_row = attn_ptr + i * N;
            float* out_row  = out_base + i * C;  // stride = C（不是 head_dim）
            for (int64_t d = 0; d < head_dim; d++) out_row[d] = 0.0f;
            for (int64_t j = 0; j < N; j++) {
                float  attn_val = attn_row[j];
                float* v_row    = v_ptr + j * head_dim;
                int64_t d = 0;
                for (; d + 7 < head_dim; d += 8) {
                    out_row[d]   += attn_val * v_row[d];
                    out_row[d+1] += attn_val * v_row[d+1];
                    out_row[d+2] += attn_val * v_row[d+2];
                    out_row[d+3] += attn_val * v_row[d+3];
                    out_row[d+4] += attn_val * v_row[d+4];
                    out_row[d+5] += attn_val * v_row[d+5];
                    out_row[d+6] += attn_val * v_row[d+6];
                    out_row[d+7] += attn_val * v_row[d+7];
                }
                for (; d + 3 < head_dim; d += 4) {
                    out_row[d]   += attn_val * v_row[d];
                    out_row[d+1] += attn_val * v_row[d+1];
                    out_row[d+2] += attn_val * v_row[d+2];
                    out_row[d+3] += attn_val * v_row[d+3];
                }
                for (; d < head_dim; d++) out_row[d] += attn_val * v_row[d];
            }
        }
    }
    }
#endif
    TIMING_END("op_window_attention::attn_v_matmul");

    } // end for (cur_h)

    // per-head 循环结束，释放临时缓冲区和 Q/K/V
    tensor_destroy(attn_1h);
    attn_1h = NULL;
    if (rel_bias_all) { fengwu_free(rel_bias_all); rel_bias_all = NULL; }
    tensor_destroy(q);  q = NULL;  q_data = NULL;
    tensor_destroy(k);  k = NULL;  k_data = NULL;
    tensor_destroy(v);  v = NULL;  v_data = NULL;

    // 9. reshape_transpose 已消除：attn@V 直接写入 [nW*B, N, C] 布局
    //    attn_out 即为 attn_reshaped，无需额外 tensor 和数据搬运
    
    // 10. Projection
    TIMING_START("op_window_attention::projection");
    // proj_weight实际shape: [C, C] (PyTorch格式)
    Tensor* proj_out = tensor_create_hbm((int64_t[]){B * num_windows * N, C}, 2, DTYPE_FP32, ctx->numa_node);
    
    // 定义 proj_out_data，供两个分支使用
    float* proj_out_data = (float*)proj_out->data;
    
#if USE_CBLAS_FOR_WINDOW_ATTENTION && defined(MTO4)

#if USE_SHGEMM
    // ==================== 混合精度 shgemm 路径 ====================
    // 条件：有 FP16 权重 且 矩阵规模足够大（mnk > SGEMM_PARALLEL_THRESHOLD）
    int64_t proj_mnk_check = (int64_t)(B * num_windows * N) * C * C;
    if (config->proj_weight_fp16) {
        const float* attn_reshaped_data_ptr = (const float*)attn_out->data;
        
        // 将激活值转换为 FP16（复用 QKV 投影时分配的 shared_fp16_buf，避免重复 malloc）
        int64_t proj_input_size = B * num_windows * N * C;
        void* attn_fp16 = NULL;
        if (shared_fp16_buf) {
            // 复用已有缓冲区，直接重新转换内容
            convert_fp32_to_fp16(shared_fp16_buf, attn_reshaped_data_ptr, (size_t)proj_input_size);
            attn_fp16 = shared_fp16_buf;
        } else {
            attn_fp16 = alloc_and_convert_fp32_to_fp16(attn_reshaped_data_ptr, proj_input_size, ctx->use_hbm);
        }
        if (!attn_fp16) {
            fengwu_eprintf("ERROR: Failed to allocate FP16 buffer for projection input\n");
            goto proj_sgemm_fallback;
        }
        
        int M_proj_i = (int)(B * num_windows * N);
        int K_proj_i = (int)C;
        int N_proj_i = (int)C;
        float alpha_proj = 1.0f;
        float beta_proj = 0.0f;
        
        // cblas_shgemm: 行主序 proj_out[M,C] = attn_fp16[M,C] * proj_weight_fp16[C,C]^T
        // 根据矩阵规模选择单线程或多线程并行策略
        int64_t proj_mnk = (int64_t)M_proj_i * N_proj_i * K_proj_i;
        if (proj_mnk > SGEMM_PARALLEL_THRESHOLD) {
            int max_th_proj = omp_get_max_threads();
            if (max_th_proj <= 0) max_th_proj = 8;

            // 高瘦矩阵：M 很小但 N 很大时，沿 N（列）维度分块
            if (M_proj_i < 1000 && N_proj_i >= max_th_proj * 4) {
                #pragma omp parallel num_threads(max_th_proj)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int cols_per_thread = N_proj_i / nthreads;
                    int remainder = N_proj_i % nthreads;
                    int my_start = tid * cols_per_thread + (tid < remainder ? tid : remainder);
                    int my_cols = cols_per_thread + (tid < remainder ? 1 : 0);
                    
                    if (my_cols > 0) {
                        const void* w_chunk = (const char*)config->proj_weight_fp16 + (int64_t)my_start * K_proj_i * sizeof(uint16_t);
                        float* c_chunk = proj_out_data + my_start;
                        cblas_shgemm(CblasRowMajor, CblasNoTrans, CblasTrans,
                                     M_proj_i, my_cols, K_proj_i,
                                     alpha_proj, attn_fp16, K_proj_i,
                                     w_chunk, K_proj_i,
                                     beta_proj, c_chunk, N_proj_i);
                    }
                }
            } else {
                // 默认：沿 M 维度分块并行
                #pragma omp parallel num_threads(max_th_proj)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int rows_per_thread = M_proj_i / nthreads;
                    int remainder = M_proj_i % nthreads;
                    int my_start = tid * rows_per_thread + (tid < remainder ? tid : remainder);
                    int my_rows = rows_per_thread + (tid < remainder ? 1 : 0);
                    
                    if (my_rows > 0) {
                        const void* a_chunk = (const char*)attn_fp16 + (int64_t)my_start * K_proj_i * sizeof(uint16_t);
                        float* c_chunk = proj_out_data + (int64_t)my_start * N_proj_i;
                        cblas_shgemm(CblasRowMajor, CblasNoTrans, CblasTrans,
                                     my_rows, N_proj_i, K_proj_i,
                                     alpha_proj, a_chunk, K_proj_i,
                                     config->proj_weight_fp16, K_proj_i,
                                     beta_proj, c_chunk, N_proj_i);
                    }
                }
            }
        } else {
            // 小矩阵：单线程调用，避免多线程开销
            cblas_shgemm(CblasRowMajor, CblasNoTrans, CblasTrans,
                         M_proj_i, N_proj_i, K_proj_i,
                         alpha_proj, attn_fp16, K_proj_i,
                         config->proj_weight_fp16, K_proj_i,
                         beta_proj, proj_out_data, N_proj_i);
        }
        
        // 若是复用的 shared_fp16_buf，此处不 free，由函数末尾统一释放
        // 若是独立分配的（shared_fp16_buf 为 NULL 时的 fallback），则立即释放
        if (attn_fp16 != shared_fp16_buf) {
            free_fp16_buffer(attn_fp16);
        }
    } else {
proj_sgemm_fallback:
#endif // USE_SHGEMM

    // ==================== 原始 sgemm 路径 ====================
    // USE_FP16_GEMM 模式下理论上不应走到此处
    // 若确实触发，需确保 proj_weight FP32 未被释放
#if USE_SHGEMM
    if (!proj_weight || !proj_weight->data) {
        fengwu_eprintf("ERROR: proj_weight FP32 not available for fallback (already freed?)\n");
        goto cleanup_and_return;
    }
#endif
    const float* attn_reshaped_data_ptr = (const float*)attn_out->data;
    const float* proj_w_data = (const float*)proj_weight->data;
    
    // A: [M_proj, K_proj] = [B*num_windows*N, C]
    // B: [N_proj, K_proj] = [C, C]
    // C: [M_proj, N_proj] = [B*num_windows*N, C]
    int M_proj_i = (int)(B * num_windows * N);
    int K_proj_i = (int)C;
    int N_proj_i = (int)C;
    float alpha_proj = 1.0f;
    float beta_proj = 0.0f;
    
    // 初始化输出为0
    memset(proj_out_data, 0, (int64_t)M_proj_i * N_proj_i * sizeof(float));
    
    // 根据矩阵规模选择单线程或多线程并行策略
    int64_t proj_mnk = (int64_t)M_proj_i * N_proj_i * K_proj_i;
    if (proj_mnk > SGEMM_PARALLEL_THRESHOLD) {
        // 大矩阵：动态获取线程数并行
        int max_th_proj = omp_get_max_threads();
        if (max_th_proj <= 0) max_th_proj = 8;
        fengwu_printf("[PROJECTION] Using %d-thread parallel sgemm_ (M*N*K=%ld > %lld)\n",
               max_th_proj, proj_mnk, SGEMM_PARALLEL_THRESHOLD);
        // 行主序 C[M_proj,N_proj] = A[M_proj,K_proj] * B[N_proj,K_proj]^T
        {
            int num_par_threads = max_th_proj;

            // 高瘦矩阵：M 很小但 N 很大时，沿 N（列）维度分块
            if (M_proj_i < 1000 && N_proj_i >= num_par_threads * 4) {
                #pragma omp parallel num_threads(num_par_threads)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int cols_per_thread = N_proj_i / nthreads;
                    int remainder = N_proj_i % nthreads;
                    int my_start = tid * cols_per_thread + (tid < remainder ? tid : remainder);
                    int my_cols = cols_per_thread + (tid < remainder ? 1 : 0);
                    
                    if (my_cols > 0) {
                        const float* w_chunk = proj_w_data + (int64_t)my_start * K_proj_i;
                        float* c_chunk = proj_out_data + my_start;
                        char transa = 'T';
                        char transb = 'N';
                        sgemm_(&transa, &transb, &my_cols, &M_proj_i, &K_proj_i,
                               &alpha_proj, w_chunk, &K_proj_i,
                               attn_reshaped_data_ptr, &K_proj_i,
                               &beta_proj, c_chunk, &N_proj_i);
                    }
                }
            } else {
                #pragma omp parallel num_threads(num_par_threads)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int rows_per_thread = M_proj_i / nthreads;
                    int remainder = M_proj_i % nthreads;
                    int my_start = tid * rows_per_thread + (tid < remainder ? tid : remainder);
                    int my_rows = rows_per_thread + (tid < remainder ? 1 : 0);
                    
                    if (my_rows > 0) {
                        const float* a_chunk = attn_reshaped_data_ptr + (int64_t)my_start * K_proj_i;
                        float* c_chunk = proj_out_data + (int64_t)my_start * N_proj_i;
                        char transa = 'T';
                        char transb = 'N';
                        sgemm_(&transa, &transb, &N_proj_i, &my_rows, &K_proj_i,
                               &alpha_proj, proj_w_data, &K_proj_i,
                               a_chunk, &K_proj_i,
                               &beta_proj, c_chunk, &N_proj_i);
                    }
                }
            }
        }
    } else {
        // 小矩阵：单线程调用 sgemm_，避免多线程开销
        fengwu_printf("[PROJECTION] Using single-thread sgemm_ (M*N*K=%ld <= %lld)\n",
               proj_mnk, SGEMM_PARALLEL_THRESHOLD);
        char transa = 'T';
        char transb = 'N';
        sgemm_(&transa, &transb, &N_proj_i, &M_proj_i, &K_proj_i,
               &alpha_proj, proj_w_data, &K_proj_i,
               attn_reshaped_data_ptr, &K_proj_i,
               &beta_proj, proj_out_data, &N_proj_i);
    }
#if USE_SHGEMM
    } // end of shgemm else branch (sgemm fallback)
#endif
#else
    // SW平台：保留原始实现（需要转置权重）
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
    
    Tensor temp_proj_a = {attn_out->data, (int64_t[]){B * num_windows * N, C}, NULL, 2, DTYPE_FP32, B * num_windows * N * C, -1, 0};
    Tensor temp_proj_b = {proj_weight_T->data, (int64_t[]){C, C}, NULL, 2, DTYPE_FP32, C * C, -1, 0};
    
    op_matmul(&temp_proj_a, &temp_proj_b, proj_out, ctx);
    
    // 释放转置后的权重
    tensor_destroy(proj_weight_T);
#endif
    
    // 加bias
    // 使用double累加提高精度，减少累计误差
    const float* proj_bias_data = (const float*)proj_bias->data;
    // proj_out_data 已在上面定义，这里直接使用
    #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
    for (int64_t i = 0; i < B * num_windows * N; i++) {
        for (int64_t c = 0; c < C; c++) {
            proj_out_data[i * C + c] += proj_bias_data[c];
        }
    }
    TIMING_END("op_window_attention::projection");
    
    // 11. Reshape回window格式
    TIMING_START("op_window_attention::window_reverse");
    Tensor proj_windows = {proj_out->data, (int64_t[]){B * num_windows, window_size_h, window_size_w, C}, NULL, 4, DTYPE_FP32, B * num_windows * N * C, -1, 0};
    
    // 12-14. 融合 window_reverse + reverse_cyclic_shift + crop
    // 直接从 window 布局写到 output，跳过中间 merged tensor
    TIMING_START("op_window_attention::reverse_cyclic_shift");
    
    if (config->shift_size[0] > 0) {
        // 融合 window_reverse + reverse_shift (+ crop)
        // reverse_shift 语义: unshifted[dst] = merged[src]
        // op_cyclic_shift(merged, unshifted, shift_h, shift_w) 中:
        //   unshifted[dst] = merged[(dst - shift_h) % pH]
        // 所以 src = h_in_padded 时, dst = (h_in_padded + shift_h) % pH
        const float* win_data = (const float*)proj_out->data;
        float* output_data = (float*)output->data;
        int64_t num_h = pH / window_size_h;
        int64_t num_w = pW / window_size_w;
        int32_t shift_h = config->shift_size[0];
        int32_t shift_w = config->shift_size[1];
        
        #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B; b++) {
            for (int64_t nh = 0; nh < num_h; nh++) {
                for (int64_t nw = 0; nw < num_w; nw++) {
                    for (int64_t wh = 0; wh < window_size_h; wh++) {
                        int64_t h_in_padded = nh * window_size_h + wh;
                        int64_t dst_h = (h_in_padded + shift_h) % pH;
                        if (dst_h >= H) continue;  // crop
                        
                        int64_t in_base = (((b * num_h + nh) * num_w + nw) * window_size_h + wh) * window_size_w * C;
                        
                        for (int64_t ww = 0; ww < window_size_w; ww++) {
                            int64_t w_in_padded = nw * window_size_w + ww;
                            int64_t dst_w = (w_in_padded + shift_w) % pW;
                            if (dst_w >= W) continue;  // crop
                            
                            int64_t src_idx = in_base + ww * C;
                            int64_t dst_idx = ((b * H + dst_h) * W + dst_w) * C;
                            memcpy(&output_data[dst_idx], &win_data[src_idx], C * sizeof(float));
                        }
                    }
                }
            }
        }
        if (padded_input && (pad_h > 0 || pad_w > 0)) {
            tensor_destroy(padded_input);
        }
        
    } else if (pad_h > 0 || pad_w > 0) {
        // 融合 window_reverse + crop（无 shift）
        const float* win_data = (const float*)proj_out->data;
        float* output_data = (float*)output->data;
        int64_t num_h = pH / window_size_h;
        int64_t num_w = pW / window_size_w;
        
        #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B; b++) {
            for (int64_t nh = 0; nh < num_h; nh++) {
                for (int64_t nw = 0; nw < num_w; nw++) {
                    for (int64_t wh = 0; wh < window_size_h; wh++) {
                        int64_t h = nh * window_size_h + wh;
                        if (h >= H) continue;  // crop
                        
                        int64_t w_start = nw * window_size_w;
                        int64_t copy_w = (w_start + window_size_w <= W) ? window_size_w : (W > w_start ? W - w_start : 0);
                        if (copy_w <= 0) continue;
                        
                        int64_t in_base = (((b * num_h + nh) * num_w + nw) * window_size_h + wh) * window_size_w * C;
                        int64_t out_base = ((b * H + h) * W + w_start) * C;
                        memcpy(&output_data[out_base], &win_data[in_base], copy_w * C * sizeof(float));
                    }
                }
            }
        }
        tensor_destroy(padded_input);
        
    } else {
        // 无 shift 无 padding，直接 window_reverse 到 output
        op_window_reverse(&proj_windows, output, window_size_h, window_size_w, pH, pW);
    }
    TIMING_END("op_window_attention::reverse_cyclic_shift");
    
    // 清理（x_windows, shifted_x, q, k, v, attn 已在上面提前释放）
    tensor_destroy(attn_out);
    tensor_destroy(proj_out);
    if (shared_fp16_buf) { free_fp16_buffer(shared_fp16_buf); shared_fp16_buf = NULL; }
    return;

cleanup_and_return:
    // 错误清理路径
    fengwu_eprintf( "ERROR: Cleaning up after error in window_attention\n");
    fflush(stderr);
    
    // 清理已分配的资源（需要检查是否已分配，部分可能已提前释放）
    if (x_windows) tensor_destroy(x_windows);
    if (proj_tmp) fengwu_free(proj_tmp);
    if (q) tensor_destroy(q);
    if (k) tensor_destroy(k);
    if (v) tensor_destroy(v);
    if (attn_1h) tensor_destroy(attn_1h);
    if (rel_bias_all) fengwu_free(rel_bias_all);
    if (attn_out) tensor_destroy(attn_out);
    if (proj_out) tensor_destroy(proj_out);
    if (shared_fp16_buf) { free_fp16_buffer(shared_fp16_buf); shared_fp16_buf = NULL; }
    if (pad_h > 0 || pad_w > 0) {
        if (padded_input) tensor_destroy(padded_input);
    }
    
    // 填充输出为零
    memset(output->data, 0, output->size * sizeof(float));
    TIMING_FUNC_END();
}
