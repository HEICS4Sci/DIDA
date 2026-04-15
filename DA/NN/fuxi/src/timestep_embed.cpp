#include "models.h"

namespace {
inline void swish_inplace(memory &mem, memory::data_type dtype) {
    size_t elem_count = mem.get_desc().get_size() / (dtype == memory::data_type::f32 ? sizeof(float) : sizeof(__bf16));
    if (dtype == memory::data_type::f32) {
        float *ptr = reinterpret_cast<float *>(mem.get_data_handle());
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < elem_count; ++i) {
            float x = ptr[i];
            ptr[i] = x / (1.0f + std::exp(-x));
        }
    } else {
        __bf16 *ptr = reinterpret_cast<__bf16 *>(mem.get_data_handle());
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < elem_count; ++i) {
            float x = bf16_to_f32_fast(ptr[i]);
            float y = x / (1.0f + std::exp(-x));
            ptr[i] = f32_to_bf16_fast(y);
        }
    }
}
}

TimestepEmbed::TimestepEmbed(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
dnnl::memory::desc input_md, memory::desc output_md, int frequency, bool periodic) : ModuleBase(name, dc, mm, dtype) {
    try {
        frequency_ = frequency;
        is_periodic_ = periodic;

        memory::dims middle_dims = output_md.get_dims();
        middle_dims[middle_dims.size() - 1] = frequency_;
        middle_md_ = memory::desc(middle_dims, dtype_, memory::format_tag::ab);
        // middle_ = memory(middle_md, dc_->get_engine());
        // middle_2_ = memory(output_md, dc_->get_engine());
        mm_->notice(105, middle_md_);
        mm_->notice(106, output_md);

        mlp1_ = new Linear(name_ + ".mlp.0", dc_, mm_, dtype_, middle_md_, output_md, true);
        mlp2_ = new Linear(name_ + ".mlp.2", dc_, mm_, dtype_, output_md, output_md, true);
        auto input_dims = input_md.get_dims();
        int embed_dim = frequency / input_dims[1];
        
        memory::desc omega_md(
            {embed_dim / 2}, memory::data_type::f32, memory::format_tag::a
        );
        omega_ = memory(omega_md, dc_->get_engine());
        float *omega_h = reinterpret_cast<float *>(omega_.get_data_handle());
        if (is_periodic_) {
            for (int i = 0; i < embed_dim / 2; i++) {
                omega_h[i] = i;
            }
        } else {
            for (int i = 0; i < embed_dim / 2; i++) {
                omega_h[i] = 1.0f / powf((float) max_period_, (float)i / (embed_dim / 2.0f));
            }
        }

        if (dtype_ == memory::data_type::bf16) {
            input_f32_md_ = memory::desc(
                input_dims, memory::data_type::f32, input_md.get_strides()
            );
            mm_->notice(103, input_f32_md_);
            // input_f32_ = memory(input_f32_md, dc_->get_engine());
            middle_f32_md_ = memory::desc(
                middle_dims, memory::data_type::f32, memory::format_tag::ab
            );
            mm_->notice(104, middle_f32_md_);
            // middle_f32_ = memory(middle_f32_md, dc_->get_engine());
            reorder_input_ = reorder({
                dc_->get_engine(), input_md, dc_->get_engine(), input_f32_md_
            });
            reorder_middle_ = reorder({
                dc_->get_engine(), middle_f32_md_, dc_->get_engine(), middle_md_
            });
        }
        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

// 2D, ax1 to 2D
void TimestepEmbed::forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif
        memory input_f32;
        memory middle_f32;
        memory middle = mm_->get_memory(105, middle_md_);
        memory middle_2 = mm_->get_memory(106, output.get_desc());
        if (dtype_ == memory::data_type::f32) {
            input_f32 = input;
            middle_f32 = middle;
        } else {
            input_f32 = mm_->get_memory(103, input_f32_md_);
            reorder_input_.execute(stream, input, input_f32);
            middle_f32 = mm_->get_memory(104, middle_f32_md_);
        }
        stream.wait();
        float *input_f32_ptr = reinterpret_cast<float*>(input_f32.get_data_handle());
        float *omega_ptr = reinterpret_cast<float*>(omega_.get_data_handle());
        float *middle_f32_ptr = reinterpret_cast<float*>(middle_f32.get_data_handle());
        if (is_periodic_) {
            for (int i = 0; i < input_f32.get_desc().get_size() / sizeof(float); i++) {
                int base = i * frequency_;
                for (int j = 0; j < frequency_ / 2; j++) {
                    middle_f32_ptr[base + j] = sinf(2 * M_PI * input_f32_ptr[i] * omega_ptr[j]);
                }
                base += frequency_ / 2;
                for (int j = 0; j < frequency_ / 2; j++) {
                    middle_f32_ptr[base + j] = cosf(2 * M_PI *  input_f32_ptr[i] * omega_ptr[j]);
                }
            }
        } else {
            for (int i = 0; i < input_f32.get_desc().get_size() / sizeof(float); i++) {
                int base = i * frequency_;
                for (int j = 0; j < frequency_ / 2; j++) {
                    middle_f32_ptr[base + j] = sinf(input_f32_ptr[i] * omega_ptr[j]);
                }
                base += frequency_ / 2;
                for (int j = 0; j < frequency_ / 2; j++) {
                    middle_f32_ptr[base + j] = cosf(input_f32_ptr[i] * omega_ptr[j]);
                }
            }
        }

        // for (int j = 0; j < frequency_; j++) {
        //     std::cout << middle_f32_ptr[j] << " ";
        // }
        // std::cout << std::endl;
        // print_stats(middle_f32, dc_->get_engine(), stream);

        if (dtype_ == memory::data_type::bf16) {
            reorder_middle_.execute(stream, middle_f32, middle);
        }
        
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(middle, name_ + ".middle");
        #endif

        mlp1_->forward(middle, middle_2, stream);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(middle_2, name_ + ".middle_2");
        #endif
        stream.wait();
        swish_inplace(middle_2, dtype_);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(middle_2, name_ + ".middle_2_after_silu");
        #endif
        mlp2_->forward(middle_2, output, stream);
        stream.wait();
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}