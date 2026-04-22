#include "models.h"
#include <iostream>
#include <cmath>
#include <omp.h>

LayerNorm::LayerNorm(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc input_md, dnnl::memory::desc output_md, float eps,
    bool elementwise_affine) : ModuleBase(name, dc, mm, dtype) {

    try {
        elementwise_affine_ = elementwise_affine;

        // Step1
        if (elementwise_affine_) {
            weights_ = dc->get_memory(name_ + ".weight", memory::data_type::f32);
        }

        if (dtype_ == dnnl::memory::data_type::bf16) {
            // Step2
            input_f32_md_ = dnnl::memory::desc(
                input_md.get_dims(), dnnl::memory::data_type::f32, input_md.get_strides() 
            );
            mm_->notice(100, input_f32_md_);
            reorder_input_ = dnnl::reorder({
                dc_->get_engine(), input_md, dc_->get_engine(), input_f32_md_
            });
            

            // Step3
            output_f32_md_ = dnnl::memory::desc(
                output_md.get_dims(), dnnl::memory::data_type::f32, output_md.get_strides()
            );
            mm_->notice(101, output_f32_md_);
            // layer_norm_ = dnnl::layer_normalization_forward({
            //     dc_->get_engine(), dnnl::prop_kind::forward_inference, input_f32_md_, output_f32_md_, eps,
            //     elementwise_affine_ ? dnnl::normalization_flags::use_scale : dnnl::normalization_flags::none
            // });

            // Step4
            reorder_output_ = dnnl::reorder({
                dc_->get_engine(), output_f32_md_, dc_->get_engine(), output_md
            });
        } else if (dtype_ == dnnl::memory::data_type::f32) {
            layer_norm_ = dnnl::layer_normalization_forward({
                dc_->get_engine(), dnnl::prop_kind::forward_inference, input_md, output_md, eps,
                elementwise_affine_ ? dnnl::normalization_flags::use_scale : dnnl::normalization_flags::none
            });
        } else {
            throw std::runtime_error("Unsupported data type");
        }
        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void LayerNorm::forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif

        memory input_f32;
        memory output_f32;

        // 1. 获取 FP32 的内存对象
        if (dtype_ == dnnl::memory::data_type::bf16) {
            input_f32 = mm_->get_memory(100, input_f32_md_);
            std::unordered_map<int, dnnl::memory> reorder_input_args;
            reorder_input_args.insert({DNNL_ARG_SRC, input});
            reorder_input_args.insert({DNNL_ARG_DST, input_f32});
            reorder_input_.execute(stream, reorder_input_args);
            
            // 【极其重要】：因为马上要用 CPU 裸指针读取，必须等待 oneDNN 异步队列完成
            stream.wait(); 
        } else {
            input_f32 = input;
        }

        output_f32 = (dtype_ == dnnl::memory::data_type::bf16) ? mm_->get_memory(101, output_f32_md_) : output;

        // 2. 解析维度，获取 M (外层循环总数) 和 K (通道数，即归一化维度)
        auto dims = input_f32.get_desc().get_dims();
        int ndims = dims.size();
        int K = dims[ndims - 1]; // 最后一个维度，例如 1536
        long long M = 1;
        for (int i = 0; i < ndims - 1; ++i) {
            M *= dims[i];
        }

        // 3. 获取底层数据指针
        float* in_ptr = static_cast<float*>(input_f32.get_data_handle());
        float* out_ptr = static_cast<float*>(output_f32.get_data_handle());
        float* w_ptr = nullptr;
        if (elementwise_affine_) {
            w_ptr = static_cast<float*>(weights_.get_data_handle());
        }

        // ==========================================
        // 4. 手写高精度 LayerNorm 核 (对齐 PyTorch unbiased=True)
        // ==========================================
        // 获取 eps，注意检查你的类成员变量是怎么存 eps 的，假设这里叫 eps_
        float eps_val = 1e-6f; // 或者直接用你的成员变量 eps_

        #pragma omp parallel for
        for (long long i = 0; i < M; ++i) {
            const float* in_row = in_ptr + i * K;
            float* out_row = out_ptr + i * K;

            // Step 4.1: 计算均值 (使用 double 抵御 FP32 漂移)
            double sum = 0.0;
            for (int j = 0; j < K; ++j) {
                sum += in_row[j];
            }
            double mean = sum / K;

            // Step 4.2: 计算无偏方差 (Unbiased Variance, 除以 K - 1)
            double var_sum = 0.0;
            for (int j = 0; j < K; ++j) {
                double diff = in_row[j] - mean;
                var_sum += diff * diff;
            }
            // 【核心对齐点】：除以 K - 1
            double var = var_sum / (K - 1); 

            // Step 4.3: 计算标准差的倒数并执行缩放
            // 注意：PyTorch 是 float 计算，所以开根号前我们可以把 var 转回 float 
            // 保持与 PyTorch 的 torch.sqrt 行为一致
            float inv_std = 1.0f / std::sqrt(static_cast<float>(var) + eps_val);

            for (int j = 0; j < K; ++j) {
                float norm_val = static_cast<float>(in_row[j] - mean) * inv_std;
                if (w_ptr != nullptr) {
                    out_row[j] = norm_val * w_ptr[j];
                } else {
                    out_row[j] = norm_val;
                }
            }
        }
        // ==========================================

        // 5. 如果是 BF16 模式，将结果写回
        if (dtype_ == dnnl::memory::data_type::bf16) {
            std::unordered_map<int, dnnl::memory> reorder_output_args;
            reorder_output_args.insert({DNNL_ARG_SRC, output_f32});
            reorder_output_args.insert({DNNL_ARG_DST, output});
            reorder_output_.execute(stream, reorder_output_args);
            stream.wait();
        }

        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif

    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}