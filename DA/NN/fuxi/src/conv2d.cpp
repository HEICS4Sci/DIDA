#include "models.h"
#include <cstring>
#include <iostream>
#include <algorithm>

static inline __bf16 to_bf16_scalar(float x) {
    return f32_to_bf16_fast(x);
}

// --- 辅助函数 1：高性能 Im2Col ---
template <typename T>
void im2col_cpu(const T* data_im, int IC, int IH, int IW,
                int KH, int KW, int pad, int stride,
                int OH, int OW, T* data_col) {
    int channels_col = IC * KH * KW;
    #pragma omp parallel for collapse(3)
    for (int c = 0; c < channels_col; ++c) {
        for (int h = 0; h < OH; ++h) {
            for (int w = 0; w < OW; ++w) {
                int w_offset = c % KW;
                int h_offset = (c / KW) % KH;
                int c_im = c / KH / KW;
                
                int h_pad = h * stride - pad + h_offset;
                int w_pad = w * stride - pad + w_offset;
                
                int col_idx = (c * OH + h) * OW + w;
                
                if (h_pad >= 0 && h_pad < IH && w_pad >= 0 && w_pad < IW) {
                    data_col[col_idx] = data_im[(c_im * IH + h_pad) * IW + w_pad];
                } else {
                    if constexpr (std::is_same_v<T, __bf16>) {
                        data_col[col_idx] = vcvth_bf16_f32(0.0f);
                    } else {
                        data_col[col_idx] = static_cast<T>(0);
                    }
                }
            }
        }
    }
}

// --- 辅助函数 2：输出排布与 Bias ---
// GEMM 输出为 [OC, OH*OW]，正好对应 NCHW 中的连续分布，只需加 Bias 并做精度转换
void add_bias_and_format(
    void* gemm_out_ptr, void* dst_ptr, void* bias_ptr, void* workspace_ptr,
    int OC, int OH, int OW, dnnl::memory::data_type dt
) {
    size_t spatial_size = (size_t)OH * OW;
    if (dt == dnnl::memory::data_type::f32) {
        float* g_ptr = static_cast<float*>(gemm_out_ptr);
        float* d_ptr = static_cast<float*>(dst_ptr);
        float* b_ptr = static_cast<float*>(bias_ptr);

        #pragma omp parallel for collapse(2)
        for (int oc = 0; oc < OC; ++oc) {
            for (size_t i = 0; i < spatial_size; ++i) {
                d_ptr[oc * spatial_size + i] = g_ptr[oc * spatial_size + i] + b_ptr[oc];
            }
        }
    } else if (dt == dnnl::memory::data_type::bf16) {
        __bf16* g_ptr = static_cast<__bf16*>(gemm_out_ptr);
        __bf16* d_ptr = static_cast<__bf16*>(dst_ptr);
        __bf16* b_ptr = static_cast<__bf16*>(bias_ptr);
        float* ws_ptr = static_cast<float*>(workspace_ptr);

        // 1. 在 FP32 空间中加上 Bias 并做高精度累加
        #pragma omp parallel for collapse(2)
        for (int oc = 0; oc < OC; ++oc) {
            for (size_t i = 0; i < spatial_size; ++i) {
                float val = bf16_to_f32_fast(g_ptr[oc * spatial_size + i]);
                float bias = bf16_to_f32_fast(b_ptr[oc]);
                ws_ptr[oc * spatial_size + i] = val + bias;
            }
        }

        // 2. 将最终结果由 FP32 转回 BF16 写入目标张量
        #pragma omp parallel for
        for (size_t i = 0; i < (size_t)OC * spatial_size; ++i) {
            d_ptr[i] = f32_to_bf16_fast(ws_ptr[i]);
        }
    }
}

Conv2d::Conv2d(
    std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc input_md, dnnl::memory::desc output_md,
    int stride, int padding
) : ModuleBase(name, dc, mm, dtype) {
    try {
        stride_ = stride;
        padding_ = padding;

        auto in_dims = input_md.get_dims();   // [N, IC, IH, IW]
        auto out_dims = output_md.get_dims(); // [N, OC, OH, OW]
        int IC = in_dims[1];
        int OC = out_dims[1];
        int OH = out_dims[2];
        int OW = out_dims[3];

        // 1. 获取权重与 Bias (假设权重是 OIHW)
        auto weights_raw = dc_->get_memory(name_ + ".weight", dtype_);
        bias_ = dc_->get_memory(name_ + ".bias", dtype_);
        auto weights_dim = weights_raw.get_desc().get_dims(); // [OC, IC, KH, KW]
        int KH = weights_dim[2];
        int KW = weights_dim[3];

        // 2. 仿照 Deconv 重排权重，确保持续为 abcd 以供 GEMM 使用
        dnnl::memory::desc weights_md(weights_dim, dtype_, dnnl::memory::format_tag::abcd);
        weights_ = dnnl::memory(weights_md, dc_->get_engine());
        stream strm(dc_->get_engine());
        reorder({dc_->get_engine(), weights_raw.get_desc(), dc_->get_engine(), weights_md}).execute(
            strm, weights_raw, weights_
        );

        // [OC, IC*KH*KW] 格式视图用于矩阵乘
        weights_matmul_md_ = dnnl::memory::desc({OC, IC * KH * KW}, dtype_, dnnl::memory::format_tag::ab);
        weights_matmul_ = dnnl::memory(weights_matmul_md_, dc_->get_engine(), weights_.get_data_handle());

        // 3. 申请核心中间内存
        // 最庞大的 Im2Col 矩阵 [IC*KH*KW, OH*OW]。按照你的要求，Tag 设为 101，从而与 Deconv 复用显存
        im2col_md_ = dnnl::memory::desc({IC * KH * KW, OH * OW}, dtype_, dnnl::memory::format_tag::ab);
        mm_->notice(101, im2col_md_);

        // GEMM 输出矩阵 [OC, OH*OW] (Tag 设为 102)
        matmul_output_md_ = dnnl::memory::desc({OC, OH * OW}, dtype_, dnnl::memory::format_tag::ab);
        mm_->notice(100, matmul_output_md_);

        // 如果是 BF16，需要额外的 FP32 workspace 用于 Bias 加法不掉精度 (Tag 103)
        if (dtype_ == dnnl::memory::data_type::bf16) {
            workspace_md_ = dnnl::memory::desc({OC, OH, OW}, dnnl::memory::data_type::f32, dnnl::memory::format_tag::abc);
            mm_->notice(102, workspace_md_);
        }

        strm.wait();
        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << " (GEMM-based Im2Col)" << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void Conv2d::forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif

        auto in_dims = input.get_desc().get_dims();
        auto out_dims = output.get_desc().get_dims();
        auto weight_dims = weights_.get_desc().get_dims();

        int N = in_dims[0];
        int IC = in_dims[1];
        int IH = in_dims[2];
        int IW = in_dims[3];
        int OC = out_dims[1];
        int OH = out_dims[2];
        int OW = out_dims[3];
        int KH = weight_dims[2];
        int KW = weight_dims[3];

        int M = OC;
        int K = IC * KH * KW;
        int N_gemm = OH * OW;

        // 获取内存池张量
        dnnl::memory im2col_mem = mm_->get_memory(101, im2col_md_);
        dnnl::memory matmul_output = mm_->get_memory(100, matmul_output_md_);

        // 兼容 Batch size N > 1 (逐张图片处理，进一步节约内存)
        for (int n = 0; n < N; ++n) {
            // --- 第一步：Im2Col ---
            if (dtype_ == dnnl::memory::data_type::f32) {
                float* in_ptr = static_cast<float*>(input.get_data_handle()) + n * IC * IH * IW;
                im2col_cpu<float>(in_ptr, IC, IH, IW, KH, KW, padding_, stride_, OH, OW, 
                                  static_cast<float*>(im2col_mem.get_data_handle()));
            } else {
                __bf16* in_ptr = static_cast<__bf16*>(input.get_data_handle()) + n * IC * IH * IW;
                im2col_cpu<__bf16>(in_ptr, IC, IH, IW, KH, KW, padding_, stride_, OH, OW, 
                                   static_cast<__bf16*>(im2col_mem.get_data_handle()));
            }

            // --- 第二步：GEMM ---
            if (dtype_ == dnnl::memory::data_type::bf16) {
                const __bf16 alpha = vcvth_bf16_f32(1.0f);
                const __bf16 beta = vcvth_bf16_f32(0.0f);
                cblas_bgemm(
                    CblasRowMajor, CblasNoTrans, CblasNoTrans,
                    M, N_gemm, K,
                    alpha,
                    reinterpret_cast<const __bf16*>(weights_matmul_.get_data_handle()), K,
                    reinterpret_cast<const __bf16*>(im2col_mem.get_data_handle()), N_gemm,
                    beta,
                    reinterpret_cast<__bf16*>(matmul_output.get_data_handle()), N_gemm
                );
            } else {
                cblas_sgemm(
                    CblasRowMajor, CblasNoTrans, CblasNoTrans,
                    M, N_gemm, K,
                    1.0f,
                    reinterpret_cast<const float*>(weights_matmul_.get_data_handle()), K,
                    reinterpret_cast<const float*>(im2col_mem.get_data_handle()), N_gemm,
                    0.0f,
                    reinterpret_cast<float*>(matmul_output.get_data_handle()), N_gemm
                );
            }

            // --- 第三步：加偏置与写入 (如果 N>1，通过偏移指针写入对应 batch) ---
            void* out_ptr = static_cast<char*>(output.get_data_handle()) + 
                            n * OC * OH * OW * (dtype_ == dnnl::memory::data_type::f32 ? 4 : 2);
            void* ws_ptr = nullptr;

            if (dtype_ == dnnl::memory::data_type::bf16) {
                dnnl::memory workspace = mm_->get_memory(102, workspace_md_);
                ws_ptr = workspace.get_data_handle();
            }

            add_bias_and_format(matmul_output.get_data_handle(), out_ptr, bias_.get_data_handle(), ws_ptr, OC, OH, OW, dtype_);
        }
        
        // 这一步与原逻辑保持一致，等待流（如果你后续要接入GPU/SYCL的话会用到）
        stream.wait();

        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}