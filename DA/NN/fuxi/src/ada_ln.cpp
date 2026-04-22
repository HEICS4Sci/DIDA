#include "models.h"

template <typename T>
inline float to_f32(T v);

template <>
inline float to_f32<float>(float v) { return v; }

template <>
inline float to_f32<__bf16>(__bf16 v) { return bf16_to_f32_fast(v); }

template <typename T>
inline T from_f32(float v);

template <>
inline float from_f32<float>(float v) { return v; }

template <>
inline __bf16 from_f32<__bf16>(float v) { return f32_to_bf16_fast(v); }

template <typename T>
void fused_adaln_affine_inplace(T* out, const T* scale, const T* shift, size_t elem_count, int c_dim) {
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < elem_count; ++i) {
        int c = static_cast<int>(i % static_cast<size_t>(c_dim));
        float ov = to_f32<T>(out[i]);
        float sv = to_f32<T>(scale[c]);
        float shv = to_f32<T>(shift[c]);
        out[i] = from_f32<T>(ov * (sv + 1.0f) + shv);
    }
}

AdaLN::AdaLN(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc inout_md, memory::desc embed_md) : ModuleBase(name, dc, mm, dtype) {
    try {
        auto silu_pd = eltwise_forward::primitive_desc(
            dc_->get_engine(), prop_kind::forward_inference, algorithm::eltwise_swish,
            embed_md, embed_md, 1.0f, 0.0f
        );
        #ifdef FUXI_VERBOSE
        print_scratchpad_memory(silu_pd, name_ + ":silu");
        #endif
        silu_ = eltwise_forward(silu_pd);
        auto embed_output_dims = embed_md.get_dims();
        auto inout_dims = inout_md.get_dims();
        int dim = inout_dims[inout_dims.size() - 1];
        embed_output_dims[embed_output_dims.size() - 1] = 2 * dim;
        embed_output_md_ = memory::desc(
            embed_output_dims, dtype_, memory::format_tag::abcd
        );
        // embed_output_ = memory(embed_output_md, dc_->get_engine());
        mm_->notice(104, embed_md);
        mm_->notice(103, embed_output_md_);

        linear_ = new Linear(name_ + ".scale_shift.1", dc_, mm_, dtype_, embed_md, embed_output_md_, true);

        norm_ = new LayerNorm(name_ + ".norm", dc_, mm_, dtype_, inout_md, inout_md);

        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void AdaLN::forward(memory &input, memory &output, memory &embed, stream &stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif

        memory embed_output = mm_->get_memory(103, embed_output_md_);
        memory embed_tmp = mm_->get_memory(104, embed.get_desc());
        unsigned char *embed_output_handle = reinterpret_cast<unsigned char*>(embed_output.get_data_handle());
        
        auto inout_dims = input.get_desc().get_dims();
        int dim = inout_dims[inout_dims.size() - 1];
        int elem_size = dtype_ == memory::data_type::f32 ? 4 : 2;
        memory scale = memory(scale_shift_md_, dc_->get_engine(), embed_output_handle);
        memory shift = memory(scale_shift_md_, dc_->get_engine(), embed_output_handle + static_cast<size_t>(dim) * elem_size);

        silu_.execute(stream, {
            {DNNL_ARG_SRC, embed}, {DNNL_ARG_DST, embed_tmp}
        });

        // stream.wait();
        // std::cout << "Got embed_silu!" << std::endl;
        // print_stats(embed_tmp, dc_->get_engine(), stream);
        // output_memory_to_file(embed_tmp, "embed_silu.bin");

        linear_->forward(embed_tmp, embed_output, stream);

        // std::cout << "Got embed_output!" << std::endl;
        // print_stats(embed_output, dc_->get_engine(), stream);
        // output_memory_to_file(embed_output, "embed_output.bin");

        norm_->forward(input, output, stream);

        // std::cout << "Got norm_output!" << std::endl;
        // print_stats(output, dc_->get_engine(), stream);
        // output_memory_to_file(output, "norm_output.bin");

        size_t elem_count = static_cast<size_t>(inout_dims[0]) * inout_dims[1] * inout_dims[2] * inout_dims[3];
        if (dtype_ == memory::data_type::bf16) {
            fused_adaln_affine_inplace<__bf16>(
                reinterpret_cast<__bf16*>(output.get_data_handle()),
                reinterpret_cast<const __bf16*>(scale.get_data_handle()),
                reinterpret_cast<const __bf16*>(shift.get_data_handle()),
                elem_count, dim
            );
        } else {
            fused_adaln_affine_inplace<float>(
                reinterpret_cast<float*>(output.get_data_handle()),
                reinterpret_cast<const float*>(scale.get_data_handle()),
                reinterpret_cast<const float*>(shift.get_data_handle()),
                elem_count, dim
            );
        }
        stream.wait();
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}