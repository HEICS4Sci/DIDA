#include "models.h"

static inline __bf16 to_bf16_scalar(float x) {
    return f32_to_bf16_fast(x);
}

/**
 * @brief W2 权重纯转置处理 (OI -> IO)
 * @tparam T 数据类型 (float 或 bfloat16_t)
 * * 输入 w2_ptr: [out_dim, hidden_dim] (PyTorch 默认布局)
 * 输出 dst_ptr: [hidden_dim, out_dim] (标准行主序)
 */
template <typename T>
void transpose_standard_impl(
    const T* __restrict w2_ptr,
    T* __restrict dst_ptr,
    int hidden_dim,
    int out_dim) 
{
    // 使用 Tiling 技巧进行转置，以提高 Cache 命中率
    // 即使是简单的转置，对于 4096x1536 这样的规模，分块转置也比朴素转置快得多
    constexpr int TILE = 32;

    #pragma omp parallel for collapse(2) schedule(static)
    for (int i = 0; i < out_dim; i += TILE) {
        for (int j = 0; j < hidden_dim; j += TILE) {
            
            // 处理每一个 TILE
            for (int ii = i; ii < std::min(i + TILE, out_dim); ++ii) {
                for (int jj = j; jj < std::min(j + TILE, hidden_dim); ++jj) {
                    // 读取源：row=ii, col=jj -> w2_ptr[ii * hidden_dim + jj]
                    // 写入目标：row=jj, col=ii -> dst_ptr[jj * out_dim + ii]
                    dst_ptr[jj * out_dim + ii] = w2_ptr[ii * hidden_dim + jj];
                }
            }
        }
    }
}

/**
 * @brief 统一接口：W2 权重标准转置
 * 此时不需要 Tk 和 Tn 参数
 */
void transpose_standard(
    const void* w2_ptr,
    void* dst_ptr,
    int in_dim,
    int out_dim,
    memory::data_type dt) 
{
    if (dt == memory::data_type::f32) {
        transpose_standard_impl<float>(
            static_cast<const float*>(w2_ptr),
            static_cast<float*>(dst_ptr),
            in_dim, out_dim
        );
    } 
    else if (dt == memory::data_type::bf16) {
        transpose_standard_impl<__bf16>(
            static_cast<const __bf16*>(w2_ptr),
            static_cast<__bf16*>(dst_ptr),
            in_dim, out_dim
        );
    }
    else {
        throw std::runtime_error("Unsupported data type for W2 transformation.");
    }
}

SwiGLU_FFN::SwiGLU_FFN(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
        dnnl::memory::desc inout_md, int hidden_dim, int multiple_of) : ModuleBase(name, dc, mm, dtype) {
    try {
        auto inout_dims = inout_md.get_dims();
        int ndim = inout_dims.size();
        int dim = inout_dims[ndim - 1];
        if (hidden_dim == -1) {
            hidden_dim = 8 * dim / 3;
            hidden_dim = multiple_of * ((hidden_dim + multiple_of - 1) / multiple_of);        
        }
        dim_ = dim;
        hidden_dim_ = hidden_dim;
        row_count_ = 1;
        for (int i = 0; i < ndim - 1; i++) {
            row_count_ *= inout_dims[i];
        }
        w1_out_md_ = memory::desc(
            {inout_dims[0], inout_dims[1], inout_dims[2], hidden_dim}, dtype_, memory::format_tag::abcd
        );
        // w1_out_ = memory(w1_out_md, dc_->get_engine());
        // w3_out_ = memory(w1_out_md, dc_->get_engine());
        mm_->notice(103, w1_out_md_);
        mm_->notice(104, w1_out_md_);

        w1_ = dc_->get_memory(name_ + ".w1.weight.transposed", dtype_);
        w2_ = dc_->get_memory(name_ + ".w2.weight.transposed", dtype_);
        w3_ = dc_->get_memory(name_ + ".w3.weight.transposed", dtype_);

        // w1_ = memory(w1_raw.get_desc(), dc_->get_engine());
        // w2_ = memory(w1_raw.get_desc(), dc_->get_engine(), w1_raw.get_data_handle());
        // w3_ = memory(w1_raw.get_desc(), dc_->get_engine(), w2_raw.get_data_handle());

        // transpose_standard((const void *)w1_raw.get_data_handle(), w1_.get_data_handle(),
        // dim, hidden_dim, dtype_);

        // transpose_standard((const void *)w2_raw.get_data_handle(), w2_.get_data_handle(),
        // hidden_dim, dim, dtype_);

        // transpose_standard((const void *)w3_raw.get_data_handle(), w3_.get_data_handle(),
        // dim, hidden_dim, dtype_);

        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void SwiGLU_FFN::forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif
        // 80000x1536
        memory w1_out = mm_->get_memory(103, w1_out_md_);
        memory w3_out = mm_->get_memory(104, w1_out_md_);
        stream.wait();

        if (dtype_ == memory::data_type::bf16) {
            const __bf16 alpha = vcvth_bf16_f32(1.0f);
            const __bf16 beta0 = vcvth_bf16_f32(0.0f);

            cblas_bgemm(
                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                row_count_, hidden_dim_, dim_,
                alpha, reinterpret_cast<const __bf16 *>(input.get_data_handle()), dim_,
                reinterpret_cast<const __bf16 *>(w1_.get_data_handle()), hidden_dim_,
                beta0, reinterpret_cast<__bf16 *>(w1_out.get_data_handle()), hidden_dim_
            );
            cblas_bgemm(
                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                row_count_, hidden_dim_, dim_,
                alpha, reinterpret_cast<const __bf16 *>(input.get_data_handle()), dim_,
                reinterpret_cast<const __bf16 *>(w3_.get_data_handle()), hidden_dim_,
                beta0, reinterpret_cast<__bf16 *>(w3_out.get_data_handle()), hidden_dim_
            );

            auto *w1_ptr = reinterpret_cast<__bf16 *>(w1_out.get_data_handle());
            auto *w3_ptr = reinterpret_cast<__bf16 *>(w3_out.get_data_handle());
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < (size_t)row_count_ * hidden_dim_; ++i) {
                float w1 = bf16_to_f32_fast(w1_ptr[i]);
                float w3 = bf16_to_f32_fast(w3_ptr[i]);
                float swish = w1 / (1.0f + expf(-w1));
                w1_ptr[i] = f32_to_bf16_fast(swish * w3);
            }

            cblas_bgemm(
                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                row_count_, dim_, hidden_dim_,
                alpha, reinterpret_cast<const __bf16 *>(w1_out.get_data_handle()), hidden_dim_,
                reinterpret_cast<const __bf16 *>(w2_.get_data_handle()), dim_,
                beta0, reinterpret_cast<__bf16 *>(output.get_data_handle()), dim_
            );
        } else {
            // 80000x6144
            cblas_sgemm(
                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                row_count_, hidden_dim_, dim_,
                1.0f, (const float *)input.get_data_handle(), dim_, 
                (const float *)w1_.get_data_handle(), hidden_dim_, 
                0.0f, (float *)w1_out.get_data_handle(), hidden_dim_
            );
            cblas_sgemm(
                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                row_count_, hidden_dim_, dim_,
                1.0f, (const float *)input.get_data_handle(), dim_, 
                (const float *)w3_.get_data_handle(), hidden_dim_, 
                0.0f, (float *)w3_out.get_data_handle(), hidden_dim_
            );
            
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < (size_t)row_count_ * hidden_dim_; ++i) {
                float w1 = reinterpret_cast<float*>(w1_out.get_data_handle())[i];
                float w3 = reinterpret_cast<float*>(w3_out.get_data_handle())[i]; 
                float swish = w1 / (1.0f + expf(-w1));
                reinterpret_cast<float*>(w1_out.get_data_handle())[i] = swish * w3;
            }

            cblas_sgemm(
                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                row_count_, dim_, hidden_dim_,
                1.0f, (const float *)w1_out.get_data_handle(), hidden_dim_, 
                (const float *)w2_.get_data_handle(), dim_, 
                0.0f, (float *)output.get_data_handle(), dim_
            );
        }

        // stream.wait();
        // std::cout << "Got input of w2!" << std::endl;
        // print_stats(w1_out, dc_->get_engine(), stream);

        // std::cout << "Got output!" << std::endl;
        // print_stats(output, dc_->get_engine(), stream);
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}

