#include "models.h"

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
        
        // Maybe need to fix
        scale_shift_md_ = memory::desc(
            {embed_output_dims[0], embed_output_dims[1], embed_output_dims[2], dim}, dtype_, memory::format_tag::abcd
        );
        auto one_md = memory::desc(
            {1, 1, 1, 1}, dtype_, memory::format_tag::abcd
        );
        one_ = memory(one_md, dc_->get_engine());
        float *one_handle = reinterpret_cast<float*>(one_.get_data_handle());
        *one_handle = 1.0f;

        norm_ = new LayerNorm(name_ + ".norm", dc_, mm_, dtype_, inout_md, inout_md);
        auto scale_add_1_pd = binary::primitive_desc(
            dc_->get_engine(), algorithm::binary_add, scale_shift_md_, one_md, scale_shift_md_
        );
        #ifdef FUXI_VERBOSE
        print_scratchpad_memory(scale_add_1_pd, name_ + ":scale add 1");
        #endif
        scale_add_1_ = binary(scale_add_1_pd);
        auto scaling_pd = binary::primitive_desc(
            dc_->get_engine(), algorithm::binary_mul, inout_md, scale_shift_md_, inout_md
        );
        #ifdef FUXI_VERBOSE
        print_scratchpad_memory(scaling_pd, name_ + ":scaling");
        #endif
        scaling_ = binary(scaling_pd);
        auto shifting_pd = binary::primitive_desc(
            dc_->get_engine(), algorithm::binary_add, inout_md, scale_shift_md_, inout_md
        );
        #ifdef FUXI_VERBOSE
        print_scratchpad_memory(shifting_pd, name_ + ":shifting");
        #endif
        shifting_ = binary(shifting_pd);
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
        float *embed_output_handle = reinterpret_cast<float*>(embed_output.get_data_handle());
        
        auto inout_dims = input.get_desc().get_dims();
        int dim = inout_dims[inout_dims.size() - 1];
        memory scale = memory(scale_shift_md_, dc_->get_engine(), embed_output_handle);
        memory shift = memory(scale_shift_md_, dc_->get_engine(), embed_output_handle + dim);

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

        scale_add_1_.execute(stream, {
            {DNNL_ARG_SRC_0, scale}, {DNNL_ARG_SRC_1, one_}, {DNNL_ARG_DST, scale}
        });
        scaling_.execute(stream, {
            {DNNL_ARG_SRC_0, output}, {DNNL_ARG_SRC_1, scale}, {DNNL_ARG_DST, output}
        });
        shifting_.execute(stream, {
            {DNNL_ARG_SRC_0, output}, {DNNL_ARG_SRC_1, shift}, {DNNL_ARG_DST, output}
        });
        stream.wait();
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}