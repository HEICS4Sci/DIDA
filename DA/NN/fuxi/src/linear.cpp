#include "models.h"
#include <cstring>

namespace {
inline memory::format_tag get_plain_tag(int ndims) {
    switch (ndims) {
        case 1: return memory::format_tag::a;
        case 2: return memory::format_tag::ab;
        case 3: return memory::format_tag::abc;
        case 4: return memory::format_tag::abcd;
        case 5: return memory::format_tag::abcde;
        case 6: return memory::format_tag::abcdef;
        default: throw std::runtime_error("Linear only supports ndims <= 6");
    }
}

inline __bf16 to_bf16_scalar(float x) {
    return f32_to_bf16_fast(x);
}
}

Linear::Linear(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc input_md, memory::desc output_md, bool bias) : ModuleBase(name, dc, mm, dtype) {
    try {
        weights_ = dc_->get_memory(name_ + ".weight.transposed", dtype_);
        use_bias_ = bias;
        if (use_bias_) {
            bias_ = dc_->get_memory(name_ + ".bias", dtype_);
        }
        int ndims = static_cast<int>(input_md.get_dims().size());
        in_dim_ = static_cast<int>(input_md.get_dims()[ndims - 1]);
        out_dim_ = static_cast<int>(output_md.get_dims()[ndims - 1]);
        row_count_ = 1;
        for (int i = 0; i < ndims - 1; ++i) row_count_ *= static_cast<int>(input_md.get_dims()[i]);

        input_plain_md_ = memory::desc(input_md.get_dims(), dtype_, get_plain_tag(ndims));
        output_plain_md_ = memory::desc(output_md.get_dims(), dtype_, get_plain_tag(ndims));
        weights_plain_md_ = memory::desc({in_dim_, out_dim_}, dtype_, memory::format_tag::ab);
       
        if (input_plain_md_ != input_md) {
            reorder_input_ = new reorder({dc_->get_engine(), input_md, dc_->get_engine(), input_plain_md_});
            mm_->notice(100, input_plain_md_);
        }
        if (weights_.get_desc() != weights_plain_md_) {
            reorder_weights_ = new reorder({dc_->get_engine(), weights_.get_desc(), dc_->get_engine(), weights_plain_md_});
            mm_->notice(101, weights_plain_md_);
        }
        if (output_plain_md_ != output_md) {
            reorder_output_ = new reorder({dc_->get_engine(), output_plain_md_, dc_->get_engine(), output_md});
            mm_->notice(102, output_plain_md_);
        }

        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
        
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void Linear::forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif
        memory reordered_input;
        memory reordered_weights;
        memory reordered_output;
        if (reorder_input_) {
            reordered_input = mm_->get_memory(100, input_plain_md_);
            reorder_input_->execute(stream, input, reordered_input);
        } else {
            reordered_input = input;
        }
        if (reorder_weights_) {
            reordered_weights = mm_->get_memory(101, weights_plain_md_);
            reorder_weights_->execute(stream, weights_, reordered_weights);
        } else {
            reordered_weights = weights_;
        }
        if (reorder_output_) {
            reordered_output = mm_->get_memory(102, output_plain_md_);
        } else {
            reordered_output = output;
        }

        stream.wait();
        if (dtype_ == memory::data_type::bf16) {
            const __bf16 alpha = vcvth_bf16_f32(1.0f);
            const __bf16 beta0 = vcvth_bf16_f32(0.0f);
            #ifdef FUXI_STD_DEBUG
            output_memory_to_file(reordered_input, name_ + ".input.bin");
            output_memory_to_file(reordered_weights, name_ + ".weights.bin");
            #endif
            cblas_bgemm(
                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                row_count_, out_dim_, in_dim_,
                alpha, reinterpret_cast<const __bf16 *>(reordered_input.get_data_handle()), in_dim_,
                reinterpret_cast<const __bf16 *>(reordered_weights.get_data_handle()), out_dim_,
                beta0, reinterpret_cast<__bf16 *>(reordered_output.get_data_handle()), out_dim_
            );
            #ifdef FUXI_STD_DEBUG
            output_memory_to_file(reordered_output, name_ + ".output.bin");
            if (use_bias_)
                output_memory_to_file(bias_, name_ + ".bias.bin");
            #endif
            if (use_bias_) {
                const __bf16 *bias_ptr = reinterpret_cast<const __bf16 *>(bias_.get_data_handle());
                __bf16 *out_ptr = reinterpret_cast<__bf16 *>(reordered_output.get_data_handle());
                #pragma omp parallel for schedule(static)
                for (int r = 0; r < row_count_; ++r) {
                    __bf16 *row_ptr = out_ptr + static_cast<size_t>(r) * out_dim_;
                    for (int c = 0; c < out_dim_; ++c) {
                        float v = bf16_to_f32_fast(row_ptr[c]) + bf16_to_f32_fast(bias_ptr[c]);
                        row_ptr[c] = f32_to_bf16_fast(v);
                    }
                }
            }
            #ifdef FUXI_STD_DEBUG
            if (use_bias_)
                output_memory_to_file(reordered_output, name_ + ".output_after_bias.bin");
            #endif
        } else {
            #ifdef FUXI_STD_DEBUG
            output_memory_to_file(reordered_input, name_ + ".input.bin");
            output_memory_to_file(reordered_weights, name_ + ".weights.bin");
            #endif
            cblas_sgemm(
                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                row_count_, out_dim_, in_dim_,
                1.0f, reinterpret_cast<const float *>(reordered_input.get_data_handle()), in_dim_,
                reinterpret_cast<const float *>(reordered_weights.get_data_handle()), out_dim_,
                0.0f, reinterpret_cast<float *>(reordered_output.get_data_handle()), out_dim_
            );
            #ifdef FUXI_STD_DEBUG
            output_memory_to_file(reordered_output, name_ + ".output.bin");
            if (use_bias_)
                output_memory_to_file(bias_, name_ + ".bias.bin");
            #endif
            if (use_bias_) {
                const float *bias_ptr = reinterpret_cast<const float *>(bias_.get_data_handle());
                float *out_ptr = reinterpret_cast<float *>(reordered_output.get_data_handle());
                #pragma omp parallel for schedule(static)
                for (int r = 0; r < row_count_; ++r) {
                    float *row_ptr = out_ptr + static_cast<size_t>(r) * out_dim_;
                    #pragma omp simd
                    for (int c = 0; c < out_dim_; ++c) {
                        row_ptr[c] += bias_ptr[c];
                    }
                }
            }
            #ifdef FUXI_STD_DEBUG
            if (use_bias_)
                output_memory_to_file(reordered_output, name_ + ".output_after_bias.bin");
            #endif
        }
        if (reorder_output_) {
            reorder_output_->execute(stream, reordered_output, output);
        }
        stream.wait();
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}