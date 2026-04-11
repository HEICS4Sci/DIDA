#include "models.h"

Linear::Linear(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc input_md, memory::desc output_md, bool bias) : ModuleBase(name, dc, mm, dtype) {
    try {
        // if (dtype_ == memory::data_type::bf16) {
        weights_ = dc_->get_memory(name_ + ".weight");
        use_bias_ = bias;
        if (use_bias_) {
            bias_ = dc_->get_memory(name_ + ".bias");
        }
        // } else if (dtype_ == memory::data_type::f32) {
        //     weights_drp_ = dc_->get_reorder_pack_f32(name_ + ".weight");
        //     use_bias_ = bias;
        //     if (use_bias_) {
        //         bias_drp_ = dc_->get_reorder_pack_f32(name_ + ".bias");
        //     }
        //     weights_ = weights_drp_.memory;
        //     bias_ = bias_drp_.memory;
        // } else {
        //     throw std::runtime_error("Unsupported data type");
        // }

        int dims = input_md.get_dims().size();
        int in_dim = input_md.get_dims()[dims - 1];
        int out_dim = output_md.get_dims()[dims - 1];
        if (dims == 2) {
            memory::desc weights_reshaped_md({in_dim, out_dim}, dtype_, memory::format_tag::ba);
            weights_reshaped_ = memory(weights_reshaped_md, dc_->get_engine(), weights_.get_data_handle());
            if (use_bias_) {
                memory::desc bias_reshaped_md({1, out_dim}, dtype_, memory::format_tag::ab);
                bias_reshaped_ = memory(bias_reshaped_md, dc_->get_engine(), bias_.get_data_handle());
            }
        } else if (dims == 3) {
            memory::desc weights_reshaped_md({1, in_dim, out_dim}, dtype_, memory::format_tag::acb);
            weights_reshaped_ = memory(weights_reshaped_md, dc_->get_engine(), weights_.get_data_handle());
            if (use_bias_) {
                memory::desc bias_reshaped_md({1, 1, out_dim}, dtype_, memory::format_tag::abc);
                bias_reshaped_ = memory(bias_reshaped_md, dc_->get_engine(), bias_.get_data_handle());
            }
        } else if (dims == 4) {
            memory::desc weights_reshaped_md({1, 1, in_dim, out_dim}, dtype_, memory::format_tag::abdc);
            weights_reshaped_ = memory(weights_reshaped_md, dc_->get_engine(), weights_.get_data_handle());
            if (use_bias_) {
                memory::desc bias_reshaped_md({1, 1, 1, out_dim}, dtype_, memory::format_tag::abcd);
                bias_reshaped_ = memory(bias_reshaped_md, dc_->get_engine(), bias_.get_data_handle());
            }
        }
        
        // std::cout << "Input ndim: " << input_md.get_dims().size() << std::endl
        // std::cout << "Input dims: " << input_md.get_dims()[0] << " " << input_md.get_dims()[1] << " " << input_md.get_dims()[2] << std::endl;
        // std::cout << "Output dims: " << output_md.get_dims()[0] << " " << output_md.get_dims()[1] << " " << output_md.get_dims()[2] << std::endl;
        // std::cout << "Weight dims: " << weights_.get_desc().get_dims()[0] << " " << weights_.get_desc().get_dims()[1] << std::endl;
        // std::cout << "Input strides: " << input_md.get_strides()[0] << " " << input_md.get_strides()[1] << " " << input_md.get_strides()[2] << std::endl;
        // std::cout << "Output strides: " << output_md.get_strides()[0] << " " << output_md.get_strides()[1] << " " << output_md.get_strides()[2] << std::endl;
        // std::cout << "Weight strides: " << weights_.get_desc().get_strides()[0] << " " << weights_.get_desc().get_strides()[1] << std::endl;
        // std::cout << "Weights_reshaped_ dims: " << weights_reshaped_.get_desc().get_dims()[0] << " " << weights_reshaped_.get_desc().get_dims()[1] << " " << weights_reshaped_.get_desc().get_dims()[2] << std::endl;
        // std::cout << "Weights_reshaped_ strides: " << weights_reshaped_.get_desc().get_strides()[0] << " " << weights_reshaped_.get_desc().get_strides()[1] << " " << weights_reshaped_.get_desc().get_strides()[2] << std::endl;

        memory::desc matmul_input_md(input_md.get_dims(), dtype_, memory::format_tag::any);
        memory::desc matmul_output_md(output_md.get_dims(), dtype_, memory::format_tag::any);
        memory::desc matmul_weights_md(weights_reshaped_.get_desc().get_dims(), dtype_, memory::format_tag::any);

        // matmul::primitive_desc pd;
        if (use_bias_) {
            prim_pd_ = matmul::primitive_desc(dc_->get_engine(), matmul_input_md, matmul_weights_md,
                bias_reshaped_.get_desc(), matmul_output_md);
                // std::cout << "Created matmul primitive descriptor." << std::endl;
            prim_ = matmul(prim_pd_);
            // std::cout << "Created matmul primitive." << std::endl;
        } else {
            prim_pd_ = matmul::primitive_desc(dc_->get_engine(), matmul_input_md, matmul_weights_md,
                matmul_output_md);
                // std::cout << "Created matmul primitive descriptor." << std::endl;
            prim_ = matmul(prim_pd_);
            // std::cout << "Created matmul primitive." << std::endl;
        }
        #ifdef FUXI_VERBOSE
        print_scratchpad_memory(prim_pd_, name_ + ":prim");
        #endif
        if (prim_pd_.src_desc() != input_md) {
            reorder_input_ = new reorder({dc_->get_engine(), input_md, dc_->get_engine(), prim_pd_.src_desc()});
            mm_->notice(100, prim_pd_.src_desc());
        }
        if (prim_pd_.weights_desc() != weights_reshaped_.get_desc()) {
            reorder_weights_ = new reorder({dc_->get_engine(), weights_reshaped_.get_desc(), dc_->get_engine(), prim_pd_.weights_desc()});
            mm_->notice(101, prim_pd_.weights_desc());
        }
        if (prim_pd_.dst_desc() != output_md) {
            reorder_output_ = new reorder({dc_->get_engine(), prim_pd_.dst_desc(), dc_->get_engine(), output_md});
            mm_->notice(102, prim_pd_.dst_desc());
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
        // if (dtype_ == memory::data_type::f32) {
        //     weights_drp_.execute(stream);
        //     if (use_bias_) {
        //         bias_drp_.execute(stream);
        //     }
        // }
        memory reordered_input;
        memory reordered_weights;
        memory reordered_output;
        if (reorder_input_) {
            reordered_input = mm_->get_memory(100, prim_pd_.src_desc());
            reorder_input_->execute(stream, input, reordered_input);
        } else {
            reordered_input = input;
        }
        if (reorder_weights_) {
            reordered_weights = mm_->get_memory(101, prim_pd_.weights_desc());
            reorder_weights_->execute(stream, weights_reshaped_, reordered_weights);
        } else {
            reordered_weights = weights_reshaped_;
        }
        if (reorder_output_) {
            reordered_output = mm_->get_memory(102, prim_pd_.dst_desc());
            // reorder_output_->execute(stream, output, reordered_output);
        } else {
            reordered_output = output;
        }

        std::unordered_map<int, memory> args;
        args.insert({DNNL_ARG_SRC, reordered_input});
        args.insert({DNNL_ARG_DST, reordered_output});
        args.insert({DNNL_ARG_WEIGHTS, reordered_weights});
        if (use_bias_) args.insert({DNNL_ARG_BIAS, bias_reshaped_});
        prim_.execute(stream, args);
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