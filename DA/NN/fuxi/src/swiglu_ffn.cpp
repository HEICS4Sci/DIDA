#include "models.h"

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
        w1_out_md_ = memory::desc(
            {inout_dims[0], inout_dims[1], inout_dims[2], hidden_dim}, dtype_, memory::format_tag::abcd
        );
        // w1_out_ = memory(w1_out_md, dc_->get_engine());
        // w3_out_ = memory(w1_out_md, dc_->get_engine());
        mm_->notice(103, w1_out_md_);
        mm_->notice(104, w1_out_md_);

        w1_ = new Linear(name_ + ".w1", dc_, mm_, dtype_, inout_md, w1_out_md_, false);
        w2_ = new Linear(name_ + ".w2", dc_, mm_, dtype_, w1_out_md_, inout_md, false);
        w3_ = new Linear(name_ + ".w3", dc_, mm_, dtype_, inout_md, w1_out_md_, false);
        auto silu_pd = eltwise_forward::primitive_desc(dc_->get_engine(), prop_kind::forward_inference,
            algorithm::eltwise_swish, w1_out_md_, w1_out_md_, 1.0f, 0.0f);
        silu_ = eltwise_forward(silu_pd);
        auto mul_pd = binary::primitive_desc(dc_->get_engine(), algorithm::binary_mul,
            w1_out_md_, w1_out_md_, w1_out_md_);
        #ifdef FUXI_VERBOSE
        print_scratchpad_memory(mul_pd, name_ + ":mul");
        #endif
        mul_ = binary(mul_pd);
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
        w1_->forward(input, w1_out, stream);
        w3_->forward(input, w3_out, stream);
        // 80000x6144

        // stream.wait();
        // std::cout << "Got w1_out / w3_out!" << std::endl;
        // print_stats(w1_out, dc_->get_engine(), stream);
        // print_stats(w3_out, dc_->get_engine(), stream);

        silu_.execute(stream, {
            {DNNL_ARG_SRC, w1_out}, {DNNL_ARG_DST, w1_out}
        });
        mul_.execute(stream, {
            {DNNL_ARG_SRC_0, w1_out}, {DNNL_ARG_SRC_1, w3_out}, {DNNL_ARG_DST, w1_out}
        });

        // stream.wait();
        // std::cout << "Got input of w2!" << std::endl;
        // print_stats(w1_out, dc_->get_engine(), stream);

        w2_->forward(w1_out, output, stream);
        stream.wait();
        // std::cout << "Got output!" << std::endl;
        // print_stats(output, dc_->get_engine(), stream);
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}

