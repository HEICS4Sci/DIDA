#include "fuxi.h"
#include <iostream>
#include <chrono>
#include <ctime>
#include <iomanip>
#include <sstream>
#include <fstream>

// TODO if needed, add bf16
FUXI::FUXI(DataController *dc, MemoryManager *mm, memory::data_type dtype, memory::desc inout_md, Transformer *decoder, std::string frame_interval, std::vector<int> forecast_steps,
        std::unordered_map<std::string, std::vector<int>> &indices, std::unordered_map<std::string, memory*> &buffers) {
    inout_md_ = inout_md; 
    dc_ = dc;
    mm_ = mm;
    dtype_ = dtype;
    // if (dtype_ != memory::data_type::f32) {
    //     throw std::runtime_error("Unsupported datatype!");
    // }
    decoder_ = decoder;
    frame_interval_ = parse_duration(frame_interval);
    forecast_steps_ = forecast_steps;
    indices_ = indices;

    mean_ = buffers["mean"];
    std_ = buffers["std"];
    const_ = buffers["const"];
    channel_mask_ = buffers["channel_mask"];

    inout_fp32_md_ = memory::desc(inout_md.get_dims(), memory::data_type::f32, inout_md.get_strides());
    inout_bf16_md_ = memory::desc(inout_md.get_dims(), memory::data_type::bf16, inout_md.get_strides());
    if (dtype_ == memory::data_type::bf16) {
        // bf16 链路仅保留 decoder 内部的 bf16 staging；
        // decoder 前后的 fp32 工作区直接复用 predict() 传入的 input buffer。
        mm_->notice(121, inout_bf16_md_, MemoryTier::HBM);
    }

    // Prepare for normalize
    auto dims = inout_md.get_dims();
    one_channel_md_ = memory::desc({dims[0], 1, dims[2], dims[3]}, dtype_, memory::format_tag::abcd);
    

    // Get max of forecast_steps
    max_forcast_steps_ = 0;
    for (auto it = forecast_steps_.begin(); it != forecast_steps_.end(); it++) {
        max_forcast_steps_ = *it > max_forcast_steps_ ? *it : max_forcast_steps_;
    }

    // Prepare for reset
    scaling_channel_mask_ = binary(binary::primitive_desc(
        dc_->get_engine(), algorithm::binary_mul, inout_md, channel_mask_->get_desc(), inout_md
    ));
    reset_ = eltwise_forward(eltwise_forward::primitive_desc(
        dc_->get_engine(), prop_kind::forward_inference, algorithm::eltwise_linear, one_channel_md_, one_channel_md_, 0.0f, 0.0f
    ));
    
    // Scratch memory for sst
    // mm_->notice(10, one_channel_md_);
    // one_channel_copy_ = reorder(reorder::primitive_desc(
    //     dc_->get_engine(), one_channel_md_, dc_->get_engine(), one_channel_md_
    // ));
}

void FUXI::reset_input(memory &input, stream &stream) {
    scaling_channel_mask_.execute(stream, {
        {DNNL_ARG_SRC_0, input}, {DNNL_ARG_SRC_1, *channel_mask_}, {DNNL_ARG_DST, input}
    });
    auto zeroids = indices_["zeroid"];
    void *input_handle = input.get_data_handle();
    size_t input_channel_stride = input.get_desc().get_strides()[1];
    auto dt = input.get_desc().get_data_type();
    size_t size = dt == memory::data_type::f32 ? 4 : 2;
    for (auto it = zeroids.begin(); it != zeroids.end(); it++) {
        size_t i = *it;
        memory one_channel(one_channel_md_, dc_->get_engine(), input_handle + i * input_channel_stride * size);
        reset_.execute(stream, {
            {DNNL_ARG_SRC, one_channel}, {DNNL_ARG_DST, one_channel}
        });
    }
}

void FUXI::get_conds(std::vector<std::string> times, int step) {
    std::vector<float> hour_v, doy_v, step_v;
    int ntimes = times.size();
    for (auto it = times.begin(); it != times.end(); it++) {
        auto str = *it;
        std::tm t = {};
        std::istringstream ss(str);
        ss >> std::get_time(&t, "%Y%m%dT%H");
        t.tm_isdst = 0;
        
        std::time_t tt = std::mktime(&t);
        auto tp = std::chrono::system_clock::from_time_t(tt);

        tp = tp + step * frame_interval_;

        std::time_t tt_result = std::chrono::system_clock::to_time_t(tp);
        std::tm* res_t = std::localtime(&tt_result);

        hour_v.push_back(float(res_t->tm_hour) / 24.0f);
        doy_v.push_back(res_t->tm_yday == 365 ? 1.0f : float(res_t->tm_yday + 1) / 365.0f);

        step_v.push_back(step / decoder_->get_out_frames());
        // step_v.push_back(0.0f);
    }
    memory::desc cond_md({ntimes, 1}, dtype_, memory::format_tag::ab);
    conds_["hour"] = memory(cond_md, dc_->get_engine());
    conds_["doy"] = memory(cond_md, dc_->get_engine());
    conds_["step"] = memory(cond_md, dc_->get_engine());
    conds_["const"] = *const_;
    if (dtype_ == memory::data_type::f32) {
        write_to_dnnl_memory(hour_v.data(), conds_["hour"]);
        write_to_dnnl_memory(doy_v.data(), conds_["doy"]);
        write_to_dnnl_memory(step_v.data(), conds_["step"]);
    } else {
        std::vector<__bf16> hour_bv, doy_bv, step_bv;
        for (int i = 0; i < ntimes; i++) {
            hour_bv.push_back(f32_to_bf16(hour_v[i]));
            doy_bv.push_back(f32_to_bf16(doy_v[i]));
            step_bv.push_back(f32_to_bf16(step_v[i]));
        }
        write_to_dnnl_memory(hour_bv.data(), conds_["hour"]);
        write_to_dnnl_memory(doy_bv.data(), conds_["doy"]);
        write_to_dnnl_memory(step_bv.data(), conds_["step"]);
    }
}

#include <cstdint>
#include <cmath>
#include <algorithm>
#include <vector>
#include <omp.h>



/**
 * @brief 高性能标准化核
 * @tparam T 输入输出的数据类型 (float 或 __bf16)
 * @param logid_set 标记哪些通道需要进行 log1p 变换 (通常用 std::vector<bool>(C) 或 std::unordered_set)
 */
template <typename T>
void normalize_kernel_impl(
    void* raw_ptr, 
    const float* mean_ptr, 
    const float* std_ptr,
    const std::vector<bool>& is_log_channel,
    int N, int C, int H, int W) 
{
    T* data = static_cast<T*>(raw_ptr);
    size_t HW = (size_t)H * W;

    // 外层并行化：按样本 N 和通道 C 拆分
    #pragma omp parallel for collapse(2) schedule(static)
    for (int n = 0; n < N; ++n) {
        for (int c = 0; c < C; ++c) {
            size_t offset = (size_t)n * C * HW + (size_t)c * HW;
            T* channel_data = data + offset;
            
            float m = mean_ptr[c];
            float s_inv = 1.0f / std_ptr[c]; // 提前计算倒数变乘法
            bool do_log = is_log_channel[c];

            // 最内层循环：空间维度 HW，编译器可进行 SIMD 优化
            #pragma omp simd
            for (size_t i = 0; i < HW; ++i) {
                // 1. 读取并转为 float 进行计算
                float val;
                if constexpr (std::is_same<T, __bf16>::value) {
                    val = bf16_to_f32_fast(channel_data[i]);
                } else {
                    val = channel_data[i];
                }

                // 2. Log1p 变换分支
                if (do_log) {
                    // xr = x.clamp_min(0)
                    float xr = std::max(0.0f, val);
                    // v = log1p(xr) -> log(1 + xr)
                    float v = std::log1p(xr);
                    // v = v.clamp(0, 7)
                    val = std::max(0.0f, std::min(7.0f, v));
                }

                // 3. 标准化：y = (x - mean) / std
                float y = (val - m) * s_inv;

                // 4. 写回
                if constexpr (std::is_same<T, __bf16>::value) {
                    channel_data[i] = f32_to_bf16_fast(y);
                } else {
                    channel_data[i] = y;
                }
            }
        }
    }
}

// 统一接口
void normalize_fast(
    void* raw, 
    const float* mean, // 假设预计算张量始终是 f32
    const float* std_dev, 
    const std::vector<int>& logid, 
    int N, int C, int H, int W,
    dnnl::memory::data_type dt) 
{
    // 将 logid 转换为 lookup table 提高内核判断速度
    std::vector<bool> is_log_channel(C, false);
    for (int id : logid) if (id < C) is_log_channel[id] = true;

    if (dt == dnnl::memory::data_type::f32) {
        normalize_kernel_impl<float>(raw, mean, std_dev, is_log_channel, N, C, H, W);
    } else if (dt == dnnl::memory::data_type::bf16) {
        normalize_kernel_impl<__bf16>(raw, mean, std_dev, is_log_channel, N, C, H, W);
    }
}

void FUXI::normalize(memory &input, stream &stream) {
    // std::cout << 1 << std::endl;
    auto logids = indices_["logid"];
    // std::cout << 2 << std::endl;
    void *input_handle = input.get_data_handle();

    auto dims = input.get_desc().get_dims();
    stream.wait();
    auto dt = input.get_desc().get_data_type();
    normalize_fast(input_handle, reinterpret_cast<const float*>(mean_->get_data_handle()), reinterpret_cast<const float*>(std_->get_data_handle()), logids, dims[0], dims[1], dims[2], dims[3], dt);
    // std::cout << 3 << std::endl;
    // size_t input_channel_stride = input.get_desc().get_strides()[1];
    // // std::cout << 4 << std::endl;
    // size_t size = dtype_ == memory::data_type::f32 ? 4 : 2;
    // // std::cout << 5 << std::endl;
    // int H = input.get_desc().get_dims()[2];
    // int W = input.get_desc().get_dims()[3];
    // for (auto it = logids.begin(); it != logids.end(); it++) {
    //     size_t i = *it;
    //     // 使用submemory_desc可能导致0通道的数据被意外修改
    //     memory one_channel(one_channel_md_, dc_->get_engine(), input_handle + size_t(i) * size_t(input_channel_stride) * size_t(size));
    //     // printf("Memory Object OK\n");
    //     // memory one_channel(one_channel_md_, dc_->get_engine(), input_handle + i * input_channel_stride * size);
    //     clamp_1_.execute(stream, {
    //         {DNNL_ARG_SRC, one_channel}, {DNNL_ARG_DST, one_channel}
    //     });
    //     add_1_.execute(stream, {
    //         {DNNL_ARG_SRC, one_channel}, {DNNL_ARG_DST, one_channel}
    //     });
    //     log_.execute(stream, {
    //         {DNNL_ARG_SRC, one_channel}, {DNNL_ARG_DST, one_channel}
    //     });
    //     clamp_2_.execute(stream, {
    //         {DNNL_ARG_SRC, one_channel}, {DNNL_ARG_DST, one_channel}
    //     });
    //     stream.wait();
    // }
    // minus_mean_.execute(stream, {
    //     {DNNL_ARG_SRC_0, input}, {DNNL_ARG_SRC_1, *mean_}, {DNNL_ARG_DST, output}
    // });
    // div_std_.execute(stream, {
    //     {DNNL_ARG_SRC_0, output}, {DNNL_ARG_SRC_1, *std_}, {DNNL_ARG_DST, output}
    // });
    // stream.wait();
}

/**
 * @brief 高性能反标准化核
 * @tparam T 输入输出数据类型
 */
template <typename T>
void unnormalize_kernel_impl(
    void* data_ptr, 
    const float* mean_ptr, 
    const float* std_ptr,
    const std::vector<bool>& is_log_channel,
    int N, int C, int H, int W) 
{
    T* data = static_cast<T*>(data_ptr);
    size_t HW = (size_t)H * W;

    #pragma omp parallel for collapse(2) schedule(static)
    for (int n = 0; n < N; ++n) {
        for (int c = 0; c < C; ++c) {
            size_t offset = (size_t)n * C * HW + (size_t)c * HW;
            T* channel_data = data + offset;
            
            float m = mean_ptr[c];
            float s = std_ptr[c];
            bool do_expm1 = is_log_channel[c];

            #pragma omp simd
            for (size_t i = 0; i < HW; ++i) {
                // 1. 读取并提升到 float
                float val;
                if constexpr (std::is_same<T, __bf16>::value) {
                    val = bf16_to_f32_fast(channel_data[i]);
                } else {
                    val = (float)channel_data[i];
                }

                // 2. 反标准化：x = input * std + mean
                float x = val * s + m;

                // 3. Expm1 变换分支
                if (do_expm1) {
                    // v = x.clamp(0, 7)
                    float v = std::max(0.0f, std::min(7.0f, x));
                    // x = expm1(v) -> exp(v) - 1
                    x = std::expm1(v);
                }

                // 4. 写回
                if constexpr (std::is_same<T, __bf16>::value) {
                    channel_data[i] = f32_to_bf16_fast(x);
                } else {
                    channel_data[i] = (T)x;
                }
            }
        }
    }
}

// 统一入口
void unnormalize_fast(
    void* data, 
    const float* mean, 
    const float* std_dev, 
    const std::vector<int>& logid, 
    int N, int C, int H, int W,
    dnnl::memory::data_type dt) 
{
    std::vector<bool> is_log_channel(C, false);
    for (int id : logid) if (id < C) is_log_channel[id] = true;

    // if (dt == dnnl::memory::data_type::f32) {
        unnormalize_kernel_impl<float>(data, mean, std_dev, is_log_channel, N, C, H, W);
    // } else if (dt == dnnl::memory::data_type::bf16) {
    //     unnormalize_kernel_impl<uint16_t>(data, mean, std_dev, is_log_channel, N, C, H, W);
    // }
}

void FUXI::unnormalize(memory &input, stream &stream) {
    // std::cout << 1 << std::endl;
    auto logids = indices_["logid"];
    // std::cout << 2 << std::endl;
    void *input_handle = input.get_data_handle();

    auto dims = input.get_desc().get_dims();
    stream.wait();
    auto dt = input.get_desc().get_data_type();
    unnormalize_fast(input_handle, reinterpret_cast<const float*>(mean_->get_data_handle()), reinterpret_cast<const float*>(std_->get_data_handle()), logids, dims[0], dims[1], dims[2], dims[3], dt);

}

void FUXI::predict(memory &input, stream &stream, std::vector<std::string> times, int step) {
    #ifdef FUXI_PERFTEST
    std::cout << "Starting normalize..." << std::endl;
    #endif
    #ifdef FUXI_VERBOSE
    // print_stats(input, dc_->get_engine(), stream);
    #endif
    if (dtype_ == memory::data_type::bf16) {
        // 关闭 tag 120 后，bf16 推理路径要求外部 IO 维持 fp32，
        // 直接复用 input 作为 normalize/unnormalize 的工作区。
        if (input.get_desc().get_data_type() != memory::data_type::f32) {
            throw std::runtime_error("BF16 predict expects FP32 input/output staging when tag 120 is disabled");
        }
        memory input_fp32 = input;

        // normalize 之前及 normalize 本身均使用 fp32
        normalize(input_fp32, stream);
        memory model_input = mm_->get_memory(121, inout_bf16_md_);
        reorder({dc_->get_engine(), input_fp32.get_desc(), dc_->get_engine(), inout_bf16_md_}).execute(stream, input_fp32, model_input);

        get_conds(times, step);
        reset_input(model_input, stream);
        stream.wait();

        // normalize 输出到 unnormalize 输入：bf16
        memory model_output = mm_->get_memory(121, inout_bf16_md_);
        decoder_->forward(model_input, model_output, stream, conds_, nullptr);
        stream.wait();

        // decoder 输出直接回写到 input 这块 fp32 buffer，再原地反归一化。
        reorder({dc_->get_engine(), model_output.get_desc(), dc_->get_engine(), inout_fp32_md_}).execute(stream, model_output, input_fp32);
        unnormalize(input_fp32, stream);
        stream.wait();
        return;
    }

    normalize(input, stream);
    #ifdef FUXI_PERFTEST
    std::cout << "Normalize finished. Getting conds..." << std::endl;
    #endif
    #ifdef FUXI_VERBOSE
    print_stats(input, dc_->get_engine(), stream);
    output_memory_to_file(input, "input_normalized.bin" + std::to_string(step) + ".bin");
    #endif
    auto dims = input.get_desc().get_dims();
    memory::desc result_md(
        {dims[0], dims[1], dims[2], dims[3]}, dtype_, memory::format_tag::abcd
    );
    memory result(result_md, dc_->get_engine(), input.get_data_handle());
    get_conds(times, step);
    #ifdef FUXI_PERFTEST
    std::cout << "Conds got. Resetting input..." << std::endl;
    #endif
    reset_input(input, stream);
    #ifdef FUXI_PERFTEST
    std::cout << "Input reset. Storing sst..." << std::endl;
    #endif
    #ifdef FUXI_VERBOSE
    output_memory_to_file(input, "input_after_reset.bin" + std::to_string(step) + ".bin");
    #endif
    // 重设sst似乎是不需要的？
    // memory sst = mm_->get_memory(10, one_channel_md_);
    // void *input_handle = input.get_data_handle();
    // size_t input_channel_stride = inout_md_.get_strides()[1];
    // size_t size = dtype_ == memory::data_type::f32 ? 4 : 2;
    // memory sst_in_input(one_channel_md_, dc_->get_engine(), input_handle + size_t(68) * size * input_channel_stride);
    // one_channel_copy_.execute(stream, sst_in_input, sst);
    stream.wait();
    #ifdef FUXI_PERFTEST
    std::cout << "Starting Transformer forward..." << std::endl;
    #endif
    decoder_->forward(input, result, stream, conds_, nullptr);
    #ifdef FUXI_PERFTEST
    std::cout << "End Transformer forward." << std::endl;
    #endif
    // #ifdef FUXI_VERBOSE
    // output_memory_to_file(result, "output_before_fix.bin" + std::to_string(step) + ".bin");
    // #endif
    // one_channel_copy_.execute(stream, sst, sst_in_input);
    stream.wait();
    #ifdef FUXI_VERBOSE
    output_memory_to_file(result, "output_after_fix.bin" + std::to_string(step) + ".bin");
    #endif
    unnormalize(result, stream);
}

Forcing::Forcing(engine &eng, std::string forcing_path, memory::data_type dtype, std::vector<std::string> var, std::vector<bool> rout, int nlat, int nlon) {
    std::ifstream file(forcing_path);
    memory::desc forcing_md(
        {(long long)(var.size()), nlat, nlon}, dtype, memory::format_tag::abc
    );
    forcing_data = memory(forcing_md, eng);
    size_t bytes = forcing_md.get_size();
    std::vector<char> raw(bytes);
    file.read(raw.data(), bytes);
    write_to_dnnl_memory(raw.data(), forcing_data);
    forcing_var = var;
    rollout = rout;
    num_lat = nlat;
    num_lon = nlon;
    dt = dtype;
}

const std::vector<std::string> FUXI_CHANNEL = {
    "z50", "z100", "z150", "z200", "z250", "z300", "z400", "z500", "z600", "z700", "z850", "z925", "z1000",
    "t50", "t100", "t150", "t200", "t250", "t300", "t400", "t500", "t600", "t700", "t850", "t925", "t1000",
    "u50", "u100", "u150", "u200", "u250", "u300", "u400", "u500", "u600", "u700", "u850", "u925", "u1000",
    "v50", "v100", "v150", "v200", "v250", "v300", "v400", "v500", "v600", "v700", "v850", "v925", "v1000",
    "q50", "q100", "q150", "q200", "q250", "q300", "q400", "q500", "q600", "q700", "q850", "q925", "q1000",
    "msl", "t2m", "d2m", "sst", "ws10m", "ws100m", "u10m", "v10m", "u100m", "v100m",
    "lcc", "mcc", "hcc", "tcc",
    "ssr", "ssrd", "fdir", "ttr", "tcw", "tp"
};

const std::vector<std::string> DIDA_CHANNEL = {
    "u10m", "v10m", "t2m", "msl", "d2m", 
    "z50", "z100", "z150", "z200", "z250", "z300", "z400", "z500", "z600", "z700", "z850", "z925", "z1000",
    "q50", "q100", "q150", "q200", "q250", "q300", "q400", "q500", "q600", "q700", "q850", "q925", "q1000",
    "u50", "u100", "u150", "u200", "u250", "u300", "u400", "u500", "u600", "u700", "u850", "u925", "u1000",
    "v50", "v100", "v150", "v200", "v250", "v300", "v400", "v500", "v600", "v700", "v850", "v925", "v1000",
    "t50", "t100", "t150", "t200", "t250", "t300", "t400", "t500", "t600", "t700", "t850", "t925", "t1000"
};

/**
 * @brief 通用 Hypot (勾股定理) 实现
 * * 性能优化点：
 * 1. 使用 template 处理 f32 和 uint16_t (BF16) 逻辑。
 * 2. BF16 转换采用位移操作，避免昂贵的库函数调用。
 * 3. 使用 OpenMP static schedule 确保负载均衡。
 */

// BF16 -> F32: 补 16 个 0 恢复指数位和尾数
inline float bf16_to_f32_raw(__bf16 b) {
    return vcvtah_f32_bf16(b);
}

// F32 -> BF16: 直接截断低 16 位
inline __bf16 f32_to_bf16_raw(float f) {
    return vcvth_bf16_f32(f);
}

template <typename T>
void compute_hypot_generic_impl(const T* src0, const T* src1, T* dst, int count) {
    
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < count; ++i) {
        float val0, val1;

        if constexpr (std::is_same_v<T, __bf16>) {
            // BF16 路径
            val0 = bf16_to_f32_raw(src0[i]);
            val1 = bf16_to_f32_raw(src1[i]);
        } else {
            // F32 路径
            val0 = static_cast<float>(src0[i]);
            val1 = static_cast<float>(src1[i]);
        }

        // 计算 sqrt(a^2 + b^2)
        // 注意：在追求极致速度的推理场景，通常直接用 sqrtf(v0*v0 + v1*v1)
        // std::hypot 会慢一些，但它更安全（处理溢出）
        float res = std::sqrt(val0 * val0 + val1 * val1);

        if constexpr (std::is_same_v<T, __bf16>) {
            dst[i] = f32_to_bf16_raw(res);
        } else {
            dst[i] = static_cast<T>(res);
        }
    }
}

/**
 * @brief 动态分发接口
 * @param dt_str "f32" 或 "bf16"
 */
void compute_elementwise_hypot(
    const void* src0_ptr,
    const void* src1_ptr,
    void* dst_ptr,
    int count,
    memory::data_type dt) 
{
    if (dt == memory::data_type::f32) {
        compute_hypot_generic_impl<float>(
            static_cast<const float*>(src0_ptr),
            static_cast<const float*>(src1_ptr),
            static_cast<float*>(dst_ptr),
            count
        );
    } 
    else if (dt == memory::data_type::bf16) {
        compute_hypot_generic_impl<__bf16>(
            static_cast<const __bf16*>(src0_ptr),
            static_cast<const __bf16*>(src1_ptr),
            static_cast<__bf16*>(dst_ptr),
            count
        );
    }
}

void generate_input(engine &eng, stream &stream, memory &input, memory &inpt_gen, Forcing *forcing, memory::data_type dt, int num_lat, int num_lon) {
    memory::desc inpt_gen_md({1, (long)FUXI_CHANNEL.size(), num_lat, num_lon}, dt, memory::format_tag::abcd);
    if (inpt_gen_md != inpt_gen.get_desc()) {
        throw std::runtime_error("Wrong desc!");
    }
    memset(inpt_gen.get_data_handle(), 0, inpt_gen_md.get_size());

    memory::desc one_channel_md({1, 1, num_lat, num_lon}, dt, memory::format_tag::abcd);
    
    std::unordered_map<std::string, int> dida_to_idx;
    for (int i = 0; i < DIDA_CHANNEL.size(); i++) {
        dida_to_idx[DIDA_CHANNEL[i]] = i;
    }

    std::unordered_map<std::string, int> fuxi_to_idx;
    for (int i = 0; i < FUXI_CHANNEL.size(); i++) {
        fuxi_to_idx[FUXI_CHANNEL[i]] = i;
    }

    void *inpt_gen_handle = inpt_gen.get_data_handle();
    void *input_handle = input.get_data_handle();
    size_t size = dt == memory::data_type::f32 ? 4 : 2;
    size_t inpt_gen_channel_stride = inpt_gen_md.get_strides()[1];
    size_t input_channel_stride = input.get_desc().get_strides()[1];

    reorder channel_copy({eng, one_channel_md, eng, one_channel_md});
    eltwise_forward linear_q(eltwise_forward::primitive_desc(
        eng, prop_kind::forward_inference, algorithm::eltwise_linear, one_channel_md, one_channel_md, 1000.0f, 0.0f
    ));

    for (int i = 0; i < FUXI_CHANNEL.size(); i++) {
        auto &channel = FUXI_CHANNEL[i];
        auto it = dida_to_idx.find(channel);
        if (it != dida_to_idx.end()) {
            int source_idx = it->second;
            memory dst(one_channel_md, eng, inpt_gen_handle + size * inpt_gen_channel_stride * i);
            memory src(one_channel_md, eng, input_handle + size * input_channel_stride * source_idx);
            channel_copy.execute(stream, src, dst);
            if (channel.find('q') != std::string::npos) {
                linear_q.execute(stream, {
                    {DNNL_ARG_SRC, dst}, {DNNL_ARG_DST, dst}
                });
            }
            stream.wait();
        }
    }

    void *forcing_data_handle = forcing->forcing_data.get_data_handle();
    size_t forcing_data_channel_stride = forcing->forcing_data.get_desc().get_strides()[0];
    for (int i = 0; i < forcing->forcing_var.size(); i++) {
        auto &var = forcing->forcing_var[i];
        memory dst(one_channel_md, eng, inpt_gen_handle + size * inpt_gen_channel_stride * fuxi_to_idx[var]);
        memory src(one_channel_md, eng, forcing_data_handle + size * forcing_data_channel_stride * i);
        channel_copy.execute(stream, src, dst);
        stream.wait();
    }

    stream.wait();
    compute_elementwise_hypot(
        inpt_gen_handle + size * inpt_gen_channel_stride * fuxi_to_idx["u10m"],
        inpt_gen_handle + size * inpt_gen_channel_stride * fuxi_to_idx["v10m"],
        inpt_gen_handle + size * inpt_gen_channel_stride * fuxi_to_idx["ws10m"],
        num_lat * num_lon, dt
    );
}

void degenerate_output(engine &eng, stream &stream, memory &output, memory &opt_gen, Forcing *forcing, memory::data_type dt, int num_lat, int num_lon) {
    memory::desc opt_gen_md({1, (long)DIDA_CHANNEL.size(), num_lat, num_lon}, dt, memory::format_tag::abcd);
    if (opt_gen_md != opt_gen.get_desc()) {
        throw std::runtime_error("Wrong desc!");
    }
    memset(opt_gen.get_data_handle(), 0, opt_gen_md.get_size());
    
    memory::desc one_channel_md({1, 1, num_lat, num_lon}, dt, memory::format_tag::abcd);
    
    // std::unordered_map<std::string, int> dida_to_idx;
    // for (int i = 0; i < DIDA_CHANNEL.size(); i++) {
    //     dida_to_idx[DIDA_CHANNEL[i]] = i;
    // }

    std::unordered_map<std::string, int> fuxi_to_idx;
    for (int i = 0; i < FUXI_CHANNEL.size(); i++) {
        fuxi_to_idx[FUXI_CHANNEL[i]] = i;
    }

    void *opt_gen_handle = opt_gen.get_data_handle();
    void *output_handle = output.get_data_handle();
    size_t size = dt == memory::data_type::f32 ? 4 : 2;
    size_t opt_gen_channel_stride = opt_gen_md.get_strides()[1];
    size_t output_channel_stride = output.get_desc().get_strides()[1];

    reorder channel_copy({eng, one_channel_md, eng, one_channel_md});
    eltwise_forward linear_q(eltwise_forward::primitive_desc(
        eng, prop_kind::forward_inference, algorithm::eltwise_linear, one_channel_md, one_channel_md, 1e-3f, 0.0f
    ));

    for (int i = 0; i < DIDA_CHANNEL.size(); i++) {
        auto &channel = DIDA_CHANNEL[i];
        auto it = fuxi_to_idx.find(channel);
        if (it != fuxi_to_idx.end()) {
            int source_idx = it->second;
            memory dst(one_channel_md, eng, opt_gen_handle + size * opt_gen_channel_stride * i);
            memory src(one_channel_md, eng, output_handle + size * output_channel_stride * source_idx);
            channel_copy.execute(stream, src, dst);
            if (channel.find('q') != std::string::npos) {
                linear_q.execute(stream, {
                    {DNNL_ARG_SRC, dst}, {DNNL_ARG_DST, dst}
                });
            }
            stream.wait();
        }
    }

    void *forcing_data_handle = forcing->forcing_data.get_data_handle();
    size_t forcing_data_channel_stride = forcing->forcing_data.get_desc().get_strides()[0];
    for (int i = 0; i < forcing->forcing_var.size(); i++) {
        if (forcing->rollout[i]) {
            auto &var = forcing->forcing_var[i];
            memory dst(one_channel_md, eng, forcing_data_handle + size * forcing_data_channel_stride * i);
            memory src(one_channel_md, eng, output_handle + size * output_channel_stride * fuxi_to_idx[var]);
            channel_copy.execute(stream, src, dst);
            stream.wait();
        }
    }
}
