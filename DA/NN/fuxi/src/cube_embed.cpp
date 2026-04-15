#include "models.h"

CubeEmbed::CubeEmbed(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc input_md, dnnl::memory::desc output_md,
    int patch_size) : ModuleBase(name, dc, mm, dtype) {
    try {
        // In PyTorch version, we do a ntchw->n(tc)hw transform
        // This is not easily implemented in oneDNN, so we restrict using 4-dim tensors here
        // Step1: (Ignored) n t c h w -> n (t c) h w
        auto input_dims = input_md.get_dims();
        auto conv_dtype = (dtype_ == dnnl::memory::data_type::bf16)
            ? dnnl::memory::data_type::bf16
            : dnnl::memory::data_type::f32;
        input_md_4D_ = memory::desc(
            {input_dims[0], input_dims[1], input_dims[2], input_dims[3]},
            conv_dtype, memory::format_tag::abcd
        );

        // Step2: input_proj: Conv2d
        // In output_md, the dims should be {n, c, h, w}, but format_tag can be nhwc
        auto output_dims = output_md.get_dims();
        int N = output_dims[0];
        int H = output_dims[1];
        int W = output_dims[2];
        int C = output_dims[3];
        middle_md_ = dnnl::memory::desc({N, C, H, W},
        conv_dtype, dnnl::memory::format_tag::abcd);
        input_proj_ = new Conv2d(name_ + ".input_proj", dc_, mm_, conv_dtype,
        input_md_4D_, middle_md_, patch_size, 0);

        // Step3: n c h w -> n h w c
        // middle_ = dnnl::memory(middle_md, dc_->get_engine());
        mm_->notice(103, middle_md_);
        middle_out_md_ = memory::desc(
            {N, H, W, C}, conv_dtype, memory::format_tag::adbc
        );
        norm_out_md_ = memory::desc(
            output_md.get_dims(), dnnl::memory::data_type::f32, output_md.get_strides()
        );
        // middle_out_ = memory(middle_out_md, dc_->get_engine(), middle_.get_data_handle());
        reorder_middle_ = dnnl::reorder({
            dc_->get_engine(), middle_out_md_, dc_->get_engine(), norm_out_md_
        });

        
        // Step4: norm: LayerNorm
        norm_ = new LayerNorm(name_ + ".norm", dc_, mm_, dnnl::memory::data_type::f32,
        norm_out_md_, norm_out_md_, 1e-6, true);
        if (dtype_ == dnnl::memory::data_type::bf16) {
            mm_->notice(105, norm_out_md_);
        }
        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void CubeEmbed::forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif
        memory middle = mm_->get_memory(103, middle_md_);
        memory middle_out(middle_out_md_, dc_->get_engine(), middle.get_data_handle());
        // memory input_4D(input_md_4D_, dc_->get_engine(), input.get_data_handle());
        memory norm_out = output;
        if (dtype_ == dnnl::memory::data_type::bf16) {
            norm_out = mm_->get_memory(105, norm_out_md_);
        }
        input_proj_->forward(input, middle, stream);
        #ifdef FUXI_VERBOSE
        std::cout << "Got middle." << std::endl;
        // print_stats(middle, dc_->get_engine(), stream);
        output_memory_to_file(middle, "middle.bin");
        #endif
        reorder_middle_.execute(stream, {
            {DNNL_ARG_SRC, middle_out}, {DNNL_ARG_DST, norm_out}
        });
        norm_->forward(norm_out, norm_out, stream);
        if (dtype_ == dnnl::memory::data_type::bf16) {
            reorder({dc_->get_engine(), norm_out.get_desc(), dc_->get_engine(), output.get_desc()})
                .execute(stream, norm_out, output);
        }
        stream.wait();
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}