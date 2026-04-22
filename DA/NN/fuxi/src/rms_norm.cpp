#include "models.h"

RMSNorm::RMSNorm(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc inout_md, float eps) : ModuleBase(name, dc, mm, dtype) {
    try {
        inout_f32_md_ = memory::desc(
            inout_md.get_dims(), memory::data_type::f32,
            inout_md.get_strides()
        );
        if (dtype_ == memory::data_type::bf16) {
            mm_->notice(100, inout_f32_md_);
        }
        reorder_input_ = reorder({
            dc_->get_engine(), inout_md, dc_->get_engine(), inout_f32_md_
        });
        // if (dtype_ == memory::data_type::bf16) {
            // input_f32_ = memory(inout_f32_md, dc_->get_engine());
        memory::desc weights_md(
            {1, 1, 1, inout_f32_md_.get_dims()[3]}, dtype_, memory::format_tag::abcd
        );
        weights_ = memory(weights_md, dc_->get_engine(), dc_->get_memory(name_ + ".weight", dtype_).get_data_handle());
        // } else if (dtype_ == memory::data_type::f32) {
        //     weights_drp_ = dc_->get_reorder_pack_f32(name_ + ".weight");
        //     memory::desc weights_md(
        //         {1, 1, 1, inout_f32_md_.get_dims()[3]}, dtype_, memory::format_tag::abcd
        //     );
        //     weights_ = memory(weights_md, dc_->get_engine(), weights_drp_.memory.get_data_handle());
        // }
        reorder_output_ = reorder({
            dc_->get_engine(), inout_f32_md_, dc_->get_engine(), inout_md
        });
        // input_squared_ = memory(inout_f32_md_, dc_->get_engine());
        
        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void RMSNorm::forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif
        memory input_f32, output_f32;
        if (dtype_ == memory::data_type::bf16) {
            input_f32 = mm_->get_memory(100, inout_f32_md_);
            reorder_input_.execute(stream, input, input_f32);
            stream.wait();
            output_f32 = input_f32;
        } else {
            input_f32 = input;
            output_f32 = output;
        }
        float* in_ptr = static_cast<float*>(input_f32.get_data_handle());
        float* out_ptr = static_cast<float*>(output_f32.get_data_handle());
        void* w_raw_ptr = weights_.get_data_handle();

        auto dims = inout_f32_md_.get_dims();
        size_t batch_spatial = dims[0] * dims[1] * dims[2];
        int channels = dims[3];
        float eps = 1e-6f;

        if (dtype_ == dnnl::memory::data_type::bf16) {
            __bf16* w_ptr = static_cast<__bf16*>(w_raw_ptr);
            
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < batch_spatial; ++i) {
                float* row_in = in_ptr + i * channels;
                float* row_out = out_ptr + i * channels;
                
                double sum_sq = 0.0;
                for (int j = 0; j < channels; ++j) {
                    float val = row_in[j];
                    sum_sq += (double)val * val;
                }

                float inv_rms = 1.0f / std::sqrt((float)(sum_sq / channels) + eps); 

                for (int j = 0; j < channels; ++j) {
                    // 手动提升 bf16 权重到 float
                    float w_val = bf16_to_f32(w_ptr[j]);
                    row_out[j] = (row_in[j] * inv_rms) * w_val;
                }
            }
            reorder_output_.execute(stream, output_f32, output);
        } else {
            // ... FP32 分支保持不变 ...
            float* w_ptr = static_cast<float*>(w_raw_ptr);
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < batch_spatial; ++i) {
                float* row_in = in_ptr + i * channels;
                float* row_out = out_ptr + i * channels;
                double sum_sq = 0.0;
                for (int j = 0; j < channels; ++j) {
                    float val = row_in[j];
                    sum_sq += (double)val * val;
                }
                float inv_rms = 1.0f / std::sqrt((float)(sum_sq / channels) + eps); 
                for (int j = 0; j < channels; ++j) {
                    row_out[j] = (row_in[j] * inv_rms) * w_ptr[j];
                }
            }
        }
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}