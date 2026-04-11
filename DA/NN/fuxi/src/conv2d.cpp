#include "models.h"
#include <iostream>

Conv2d::Conv2d(
    std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc input_md, dnnl::memory::desc output_md,
    int stride, int padding
) : ModuleBase(name, dc, mm, dtype) {
    try {
        // if (dtype_ == dnnl::memory::data_type::f32) {
        //     weights_drp_ = dc->get_reorder_pack_f32(name_ + ".weight");
        //     bias_drp_ = dc->get_reorder_pack_f32(name_ + ".bias");
        //     weights_ = weights_drp_.memory;
        //     bias_ = bias_drp_.memory;
        // } else if (dtype == dnnl::memory::data_type::bf16) {
        weights_ = dc->get_memory(name_ + ".weight");
        bias_ = dc->get_memory(name_ + ".bias");
        // } else {
        //     throw std::runtime_error("Unsupported data type");
        // }
        conv_input_md_ = memory::desc(input_md.get_dims(), dtype_, memory::format_tag::any);
        conv_weights_md_ = memory::desc(weights_.get_desc().get_dims(), dtype_, memory::format_tag::any);
        conv_output_md_ = memory::desc(output_md.get_dims(), dtype_, memory::format_tag::any);

        dnnl::memory::dims strides({stride, stride}), paddings({padding, padding});
        auto conv2d_pd = dnnl::convolution_forward::primitive_desc(
            dc->get_engine(), dnnl::prop_kind::forward_inference,
            dnnl::algorithm::convolution_direct, conv_input_md_,
            conv_weights_md_, bias_.get_desc(), conv_output_md_,
            strides, paddings, paddings
        );
        #ifdef FUXI_VERBOSE
        print_scratchpad_memory(conv2d_pd, name_ + ":conv2d");
        #endif

        conv2d_ = dnnl::convolution_forward(conv2d_pd);

        if (conv2d_pd.src_desc() != input_md) {
            // conv_input_ = memory(conv2d_pd.src_desc(), dc_->get_engine());
            mm_->notice(100, conv2d_pd.src_desc());
            conv_input_md_ = conv2d_pd.src_desc();
            reorder_input_ = new reorder({dc_->get_engine(), input_md, dc_->get_engine(), conv2d_pd.src_desc()});
        }
        if (conv2d_pd.weights_desc() != weights_.get_desc()) {
            // conv_weights_ = memory(conv2d_pd.weights_desc(), dc_->get_engine());
            mm_->notice(102, conv2d_pd.weights_desc());
            conv_weights_md_ = conv2d_pd.weights_desc();
            reorder_weights_ = new reorder({dc_->get_engine(), weights_.get_desc(), dc_->get_engine(), conv2d_pd.weights_desc()});
        }
        if (conv2d_pd.dst_desc() != output_md) {
            // conv_output_ = memory(conv2d_pd.dst_desc(), dc_->get_engine());
            mm_->notice(101, conv2d_pd.dst_desc());
            conv_output_md_ = conv2d_pd.dst_desc();
            reorder_output_ = new reorder({dc_->get_engine(), conv2d_pd.dst_desc(), dc_->get_engine(), output_md});
        }
        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void Conv2d::forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif
        // if (dtype_ == dnnl::memory::data_type::f32) {
        //     weights_drp_.execute(stream);
        //     bias_drp_.execute(stream);
        // }
        // std::cout << "1" << std::endl;

        memory conv_input;
        memory conv_output;
        memory conv_weights;
        if (reorder_input_) {
            conv_input = mm_->get_memory(100, conv_input_md_);
            reorder_input_->execute(stream, input, conv_input);
        } else {
            conv_input = input;
        }
        if (reorder_weights_) {
            conv_weights = mm_->get_memory(102, conv_weights_md_);
            reorder_weights_->execute(stream, weights_, conv_weights);
        } else {
            conv_weights = weights_;
        }
        if (reorder_output_ == nullptr) {
            conv_output = output;
        } else {
            conv_output = mm_->get_memory(101, conv_output_md_);
        }
        std::unordered_map<int, dnnl::memory> conv_args;
        conv_args.insert({DNNL_ARG_SRC, conv_input});
        conv_args.insert({DNNL_ARG_WEIGHTS, conv_weights});
        conv_args.insert({DNNL_ARG_BIAS, bias_});
        conv_args.insert({DNNL_ARG_DST, conv_output});
        conv2d_.execute(stream, conv_args);
        if (reorder_output_) {
            reorder_output_->execute(stream, conv_output, output);
        }
        stream.wait();

        // naive_conv(input, weights_, bias_, output);

        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}