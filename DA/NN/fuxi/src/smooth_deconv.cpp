#include "models.h"
#include <cstring>

static inline __bf16 to_bf16_scalar(float x) {
    return f32_to_bf16_fast(x);
}

void gemm_based_deconv(
    void *gemm_out_ptr,
    void *dst_ptr,
    void *bias_ptr,
    int OC,
    memory::data_type dt
) {
    int stride = 9, pad = 1;
    int IC = 1536, IH = 200, IW = 400, OH = 1801, OW = 3600, KH = 12, KW = 12;
    if (dt == memory::data_type::f32) {
        // --- 第二步：高性能 Col2Im ---
        float* g_ptr = reinterpret_cast<float*>(gemm_out_ptr);
        float* d_ptr = reinterpret_cast<float*>(dst_ptr);
        float* b_ptr = reinterpret_cast<float*>(bias_ptr);

        // 初始化 Bias
        #pragma omp parallel for collapse(2)
        for (int oc = 0; oc < OC; ++oc) {
            for (int i = 0; i < OH * OW; ++i) {
                d_ptr[(size_t)oc * OH * OW + i] = b_ptr[oc];
            }
        }

        // 空间聚合 
        #pragma omp parallel for collapse(3)
        for (int oc = 0; oc < OC; ++oc) {
            for (int kh = 0; kh < KH; ++kh) {
                for (int kw = 0; kw < KW; ++kw) {
                    
                    int row = (oc * KH + kh) * KW + kw;
                    const float* g_row = g_ptr + (size_t)row * (IH * IW);
                    float* out_plane = d_ptr + (size_t)oc * OH * OW;
                    
                    for (int ih = 0; ih < IH; ++ih) {
                        int oh = ih * stride - pad + kh;
                        if (oh < 0 || oh >= OH) continue;
                        
                        for (int iw = 0; iw < IW; ++iw) {
                            int ow = iw * stride - pad + kw;
                            if (ow < 0 || ow >= OW) continue;
                            
                            int col = ih * IW + iw;
                            
                            #pragma omp atomic
                            out_plane[oh * OW + ow] += g_row[col];
                        }
                    }
                }
            }
        }
    } else if (dt == memory::data_type::bf16) {
        // bf16 matmul 输出，随后在 FP32 空间做 bias + col2im 聚合，最后再回写 bf16
        __bf16* g_ptr = (__bf16*)gemm_out_ptr;
        __bf16* b_ptr = (__bf16*)bias_ptr;
        float* d_ptr = (float*)dst_ptr;

        // 3. 在 FP32 空间初始化 Bias
        #pragma omp parallel for
        for (int oc = 0; oc < OC; ++oc) {
            float b_val = bf16_to_f32_fast(b_ptr[oc]);
            for (size_t i = 0; i < (size_t)OH * OW; ++i) {
                d_ptr[oc * OH * OW + i] = b_val;
            }
        }

        // 4. 高精度聚合 (FP32 累加)
        #pragma omp parallel for collapse(3)
        for (int oc = 0; oc < OC; ++oc) {
            for (int kh = 0; kh < KH; ++kh) {
                for (int kw = 0; kw < KW; ++kw) {
                    int row = (oc * KH + kh) * KW + kw;
                    const __bf16* g_row = g_ptr + (size_t)row * (IH * IW);
                    float* ws_plane = d_ptr + (size_t)oc * OH * OW;
                    
                    for (int ih = 0; ih < IH; ++ih) {
                        int oh = ih * stride - pad + kh;
                        if (oh < 0 || oh >= OH) continue;
                        for (int iw = 0; iw < IW; ++iw) {
                            int ow = iw * stride - pad + kw;
                            if (ow < 0 || ow >= OW) continue;
                            
                            // 注意：这里由于是在 FP32 空间，且每个线程处理不同的 kh, kw, oc 组合
                            // 依然需要 atomic，但现在的 atomic 是针对 float 的，速度极快且无截断
                            float val = bf16_to_f32_fast(g_row[ih * IW + iw]);
                            #pragma omp atomic
                            ws_plane[oh * OW + ow] += val;
                        }
                    }
                }
            }
        }
    }
 
}

SmoothDeconv::SmoothDeconv(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
        dnnl::memory::desc input_md, memory::desc output_md, int kernel_size, int kernel_scale,
int stride, bool bias) : ModuleBase(name, dc, mm, dtype) {
    try {
        kernel_size = stride + kernel_scale;
        memory::dims padding_l = {(kernel_size - stride) / 2, (kernel_size - stride) / 2};
        auto in_dims = input_md.get_dims();
        auto out_dims = output_md.get_dims();
        memory::dims padding_r = {
            (in_dims[2] - 1) * stride - padding_l[0] + kernel_size - out_dims[2],
            (in_dims[3] - 1) * stride - padding_l[1] + kernel_size - out_dims[3]
        };
        // output_raw_ = memory(output_raw_md, dc_->get_engine());
        // mm_->notice(103, output_raw_md_);

        // if (dtype_ == memory::data_type::bf16) {
        auto weights_raw = dc_->get_memory(name_ + ".deconv.weight", dtype_);
        auto weights_dim = weights_raw.get_desc().get_dims();

        memory::desc weights_md(
            weights_dim, dtype_, memory::format_tag::bcda
        );
        weights_ = memory(weights_md, dc_->get_engine());
        reorder({dc_->get_engine(), weights_raw.get_desc(), dc_->get_engine(), weights_md}).execute(
            stream(dc_->get_engine()), weights_raw, weights_
        );
        weights_matmul_md_ = memory::desc({weights_dim[1] * weights_dim[2] * weights_dim[3], weights_dim[0]}, dtype_, memory::format_tag::ab);
        weights_matmul_ = memory(weights_matmul_md_, dc_->get_engine(), weights_.get_data_handle());
        bias_ = dc_->get_memory(name_ + ".deconv.bias", dtype_);

        auto input_dim = input_md.get_dims();
        input_reorder_md_ = memory::desc(input_dim, dtype_, memory::format_tag::abcd);
        input_matmul_md_ = memory::desc({input_dim[0] * input_dim[1], input_dim[2] * input_dim[3]}, dtype_, memory::format_tag::ab);
        reorder_input_ = reorder({dc_->get_engine(), input_md, dc_->get_engine(), input_reorder_md_});
        mm_->notice(100, input_reorder_md_); // 预先分配 reorder_input 的内存

        matmul_output_md_ = memory::desc({weights_matmul_md_.get_dims()[0], input_matmul_md_.get_dims()[1]}, dtype_, memory::format_tag::ab);
        mm_->notice(101, matmul_output_md_); // 预先分配 matmul 输出的内存

        if (dtype_ == memory::data_type::bf16) {
            workspace_md_ = memory::desc(output_md.get_dims(), memory::data_type::f32, output_md.get_strides());
            mm_->notice(102, workspace_md_);
        }
        // output_sliced_md_ = output_raw_md_.submemory_desc(output_md.get_dims(), {0, 0, 0, 0});
        // output_slice_ = reorder(reorder::primitive_desc(dc_->get_engine(), output_sliced_md_, dc_->get_engine(), output_md));

        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void SmoothDeconv::forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif

        memory input_reorder = mm_->get_memory(100, input_reorder_md_);
        memory matmul_output = mm_->get_memory(101, matmul_output_md_);
        reorder_input_.execute(stream, input, input_reorder);
        memory input_matmul(input_matmul_md_, dc_->get_engine(), input_reorder.get_data_handle());
        stream.wait();
        int M = static_cast<int>(weights_matmul_md_.get_dims()[0]);
        int K = static_cast<int>(weights_matmul_md_.get_dims()[1]);
        int N = static_cast<int>(input_matmul_md_.get_dims()[1]);
        if (dtype_ == memory::data_type::bf16) {
            const __bf16 alpha = vcvth_bf16_f32(1.0f);
            const __bf16 beta = vcvth_bf16_f32(0.0f);
            cblas_bgemm(
                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                M, N, K,
                alpha,
                reinterpret_cast<const __bf16*>(weights_matmul_.get_data_handle()), K,
                reinterpret_cast<const __bf16*>(input_matmul.get_data_handle()), N,
                beta,
                reinterpret_cast<__bf16*>(matmul_output.get_data_handle()), N
            );
        } else {
            cblas_sgemm(
                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                M, N, K,
                1.0f,
                reinterpret_cast<const float*>(weights_matmul_.get_data_handle()), K,
                reinterpret_cast<const float*>(input_matmul.get_data_handle()), N,
                0.0f,
                reinterpret_cast<float*>(matmul_output.get_data_handle()), N
            );
        }
        stream.wait();
        auto out_dims = output.get_desc().get_dims();
        if (dtype_ == memory::data_type::f32) {
            gemm_based_deconv(matmul_output.get_data_handle(), output.get_data_handle(), bias_.get_data_handle(), out_dims[1], dtype_);
        } else if (dtype_ == memory::data_type::bf16) {
            memory workspace = mm_->get_memory(102, workspace_md_);
            gemm_based_deconv(matmul_output.get_data_handle(), workspace.get_data_handle(), bias_.get_data_handle(), output.get_desc().get_dims()[1], dtype_);
            size_t total_elements = out_dims[0] * out_dims[1] * out_dims[2] * out_dims[3];
            __bf16 *d_final_ptr = reinterpret_cast<__bf16*>(output.get_data_handle());
            float *workspace_handle = reinterpret_cast<float*>(workspace.get_data_handle());
            #pragma omp parallel for
            for (size_t i = 0; i < total_elements; ++i) {
                d_final_ptr[i] = f32_to_bf16_fast(workspace_handle[i]);
            }
        }
        

        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}