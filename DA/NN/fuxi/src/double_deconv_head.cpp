#include "models.h"

DoubleDeconvHead::DoubleDeconvHead(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    memory::desc input_md, memory::desc output_md, int upper_chans, int lower_chans,
int patch_size, int kernel_scale) : ModuleBase(name, dc, mm, dtype) {
    try {
        auto upper_dims = output_md.get_dims();
        auto lower_dims = upper_dims;
        upper_dims[1] = upper_chans;
        lower_dims[1] = lower_chans;
        
        upper_md_ = output_md.submemory_desc(upper_dims, {0, 0, 0, 0});
        lower_md_ = output_md.submemory_desc(lower_dims, {0, 0, 0, 0});
        // upper_ = memory(upper_md, dc_->get_engine());
        // lower_ = memory(lower_md, dc_->get_engine());

        upper_head_ = new SmoothDeconv(name_ + ".upper_head", dc_, mm_, dtype_, input_md, upper_md_, patch_size, kernel_scale, patch_size);
        lower_head_ = new SmoothDeconv(name_ + ".lower_head", dc_, mm_, dtype_, input_md, lower_md_, patch_size, kernel_scale, patch_size);
        
        // concat::primitive_desc concat_pd(
        //     dc_->get_engine(), 1, {upper_md, lower_md}
        // );
        // concat_ = concat(concat_pd);
        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void DoubleDeconvHead::forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif
        int H = upper_md_.get_dims()[2];
        int W = upper_md_.get_dims()[3];
        int upper_C = upper_md_.get_dims()[1];
        int size = dtype_ == memory::data_type::f32 ? 4 : 2;
        memory upper(upper_md_, dc_->get_engine(), output.get_data_handle());
        memory lower(lower_md_, dc_->get_engine(), output.get_data_handle() + size_t(upper_C) * size_t(size) * size_t(H * W));
        upper_head_->forward(input, upper, stream);
        lower_head_->forward(input, lower, stream);
        // concat_.execute(stream, {
        //     {DNNL_ARG_MULTIPLE_SRC, upper},
        //     {DNNL_ARG_MULTIPLE_SRC + 1, lower_},
        //     {DNNL_ARG_DST, output}
        // });
        stream.wait();

        // memory::desc input_md(input.get_desc().get_dims(), dtype_, memory::format_tag::abcd);
        // memory input_reordered(input_md, dc_->get_engine());
        // reorder(input, input_reordered).execute(stream, input, input_reordered);
        // stream.wait();
        // naive_deconv(input_reordered, upper_head_->weights_, lower_head_->weights_, upper_head_->bias_, lower_head_->bias_, output, upper_md_.get_dims()[1], lower_md_.get_dims()[1]);
        

        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}