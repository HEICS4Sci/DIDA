#include "models.h"

memory *SwinBlock::mask_ = nullptr;

namespace {
inline void swish_copy_kernel(memory &src, memory &dst, memory::data_type dtype) {
    size_t elem_count = src.get_desc().get_size() / (dtype == memory::data_type::f32 ? sizeof(float) : sizeof(__bf16));
    if (dtype == memory::data_type::f32) {
        const float *src_ptr = reinterpret_cast<const float *>(src.get_data_handle());
        float *dst_ptr = reinterpret_cast<float *>(dst.get_data_handle());
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < elem_count; ++i) {
            float x = src_ptr[i];
            dst_ptr[i] = x / (1.0f + std::exp(-x));
        }
    } else {
        const __bf16 *src_ptr = reinterpret_cast<const __bf16 *>(src.get_data_handle());
        __bf16 *dst_ptr = reinterpret_cast<__bf16 *>(dst.get_data_handle());
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < elem_count; ++i) {
            float x = bf16_to_f32_fast(src_ptr[i]);
            float y = x / (1.0f + std::exp(-x));
            dst_ptr[i] = f32_to_bf16_fast(y);
        }
    }
}
}

template <typename T>
inline float scalar_to_f32(T v);

template <>
inline float scalar_to_f32<float>(float v) { return v; }

template <>
inline float scalar_to_f32<__bf16>(__bf16 v) { return bf16_to_f32_fast(v); }

template <typename T>
inline T f32_to_scalar(float v);

template <>
inline float f32_to_scalar<float>(float v) { return v; }

template <>
inline __bf16 f32_to_scalar<__bf16>(float v) { return f32_to_bf16_fast(v); }

template <typename T>
void fused_scale_xmod_inplace(T* x_mod, const T* scale, size_t n, int c_dim) {
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; ++i) {
        float xv = scalar_to_f32<T>(x_mod[i]);
        float sv = scalar_to_f32<T>(scale[i % (size_t)c_dim]);
        x_mod[i] = f32_to_scalar<T>(xv * (sv + 1.0f));
    }
}

template <typename T>
void fused_gated_residual(const T* residual, const T* x_mod, const T* gate, T* out, size_t n, int c_dim) {
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; ++i) {
        float rv = scalar_to_f32<T>(residual[i]);
        float xv = scalar_to_f32<T>(x_mod[i]);
        float gv = scalar_to_f32<T>(gate[i % (size_t)c_dim]);
        out[i] = f32_to_scalar<T>(rv + xv * gv);
    }
}





// 核心逻辑：按块主序紧凑填充，处理边缘残块
template <typename T>
void fill_mask_packed_tiled(T* base, int split, int seq_len, int B, bool is_edge_window, T mask_val) {
    T* curr_ptr = base; // 运行指针，始终指向下一个待填写的内存位置

    for (int ib = 0; ib < (seq_len + B - 1) / B; ++ib) {
        int i_start = ib * B;
        int i_end = std::min(i_start + B, seq_len);
        int curr_h = i_end - i_start; // 当前块的实际高度

        for (int jb = 0; jb < (seq_len + B - 1) / B; ++jb) {
            int j_start = jb * B;
            int j_end = std::min(j_start + B, seq_len);
            int curr_w = j_end - j_start; // 当前块的实际宽度

            // 填充当前这个尺寸为 (curr_h * curr_w) 的块
            for (int i = i_start; i < i_end; ++i) {
                for (int j = j_start; j < j_end; ++j) {
                    bool is_masked = is_edge_window && 
                                   ((i < split && j >= split) || (i >= split && j < split));
                    
                    *curr_ptr = is_masked ? mask_val : (T)0;
                    curr_ptr++; 
                }
            }
        }
    }
}


SwinBlock::SwinBlock(std::string name, DataController *dc, MemoryManager *mm, memory::data_type dtype,
        memory::desc input_md, memory::desc output_md, memory::desc embed_md,
        int num_heads, int window_size, int shift_size, int n_kv_heads, int embed_dim)
: ModuleBase(name, dc, mm, dtype) {
    try {
        shift_size_ = shift_size;
        auto dims = input_md.get_dims();
        int B = dims[0];
        int H = dims[1];
        int W = dims[2];
        int C = dims[3];
        if (embed_dim == -1) {
            embed_dim = C;
        }
        sliding_ = window_size < H || window_size < W;
        cyclic_shift_ = shift_size > 0;
        int max_seq_len = sliding_ ? H * W : -1;

        norm1_ = new RMSNorm(name_ + ".norm1", dc_, mm_, dtype_, input_md);
        norm2_ = new RMSNorm(name_ + ".norm2", dc_, mm_, dtype_, input_md);

        // embed have to be 4D
        auto embed_dims = embed_md.get_dims();
        embed_dims[3] = 4 * C;
        adaln_out_md_ = memory::desc(
            embed_dims, dtype_, memory::format_tag::abcd
        );
        mm_->notice(107, adaln_out_md_);
        // adaln_out_ = memory(adaln_out_md, dc_->get_engine());
        
        int size = dtype_ == memory::data_type::bf16 ? 2 : 4;
        // void *adaln_out_handle = adaln_out_.get_data_handle();
        int Be = embed_dims[0];
        int He = embed_dims[1];
        int We = embed_dims[2];
        adaln_chunked_md_ = memory::desc(
            {Be, He, We, C}, dtype_, {He * We * 4 * C, We * 4 * C, 4 * C, 1}
        );
        // scale1_ = memory(adaln_chunked_md, dc_->get_engine(), adaln_out_handle);
        // gate1_ = memory(adaln_chunked_md, dc_->get_engine(), adaln_out_handle + C * size);
        // scale2_ = memory(adaln_chunked_md, dc_->get_engine(), adaln_out_handle + C * size * 2);
        // gate2_ = memory(adaln_chunked_md, dc_->get_engine(), adaln_out_handle + C * size * 3);
        
        // embed_tmp_ = memory(embed_md, dc_->get_engine());
        mm_->notice(103, embed_md);
        adaln_linear_ = new Linear(name_ + ".adaln.1", dc_, mm_, dtype_, embed_md, adaln_out_md_, true);
    

        int n_windows_h = H / window_size;
        int n_windows_w = W / window_size;
        int n_windows = n_windows_h * n_windows_w;
        int seq_len = window_size * window_size;

        const int BS = ATTENTION_BLK_SIZE;
        const int n_blks = (seq_len + BS - 1) / BS; 

        // generate mask
        // mask needed: n_windows * seq_len * seq_len
        if (sliding_ && cyclic_shift_ && mask_ == nullptr) {
            // 物理内存严格等于实际大小，不加任何 Padding
            memory::desc mask_md({n_windows, seq_len, seq_len}, memory::data_type::f32, memory::format_tag::abc);
            mask_ = new memory(mask_md, dc_->get_engine());
            
            void *mask_handle = mask_->get_data_handle();
            int split = window_size * (window_size - shift_size);

            for (int w = 0; w < n_windows; w++) {
                bool is_edge_window = (w >= (n_windows_h - 1) * n_windows_w);
                size_t window_offset = (size_t)w * seq_len * seq_len;

                float *w_base = static_cast<float*>(mask_handle) + window_offset;
                fill_mask_packed_tiled<float>(w_base, split, seq_len, BS, is_edge_window, -100.0f);
            }
        }

        // Step #1
        // x_mod_ = memory(input_md, dc_->get_engine());
        mm_->notice(104, input_md);
        memory::desc one_md(
            {1, 1, 1, 1}, dtype_, memory::format_tag::abcd
        );
        one_ = memory(one_md, dc_->get_engine());
        void *one_handle = one_.get_data_handle();
        if (dtype_ == memory::data_type::bf16) {
            *reinterpret_cast<unsigned short*>(one_handle) = 0x3f80;
        } else {
            *reinterpret_cast<float *>(one_handle) = 1.0f;
        }
        scale_add_one_ = binary(binary::primitive_desc(
            dc_->get_engine(), algorithm::binary_add,
            adaln_chunked_md_, one_md, adaln_chunked_md_
        ));
        scaling_ = binary(binary::primitive_desc(
            dc_->get_engine(), algorithm::binary_mul,
            input_md, adaln_chunked_md_, input_md
        ));

        // Step #2
        if (cyclic_shift_) {
            // nw ne sw se shows position before roll
            nw_md_ = input_md.submemory_desc(
                {B, shift_size, shift_size, C},
                {0, 0, 0, 0}
            );
            ne_md_ = input_md.submemory_desc(
                {B, shift_size, W - shift_size, C},
                {0, 0, 0, 0}
            );
            sw_md_ = input_md.submemory_desc(
                {B, H - shift_size, shift_size, C},
                {0, 0, 0, 0}
            );
            se_md_ = input_md.submemory_desc(
                {B, H - shift_size, W - shift_size, C},
                {0, 0, 0, 0}
            );
            // n s shows position after roll
            // x_mod_rolled_ = memory(input_md, dc_->get_engine());
            mm_->notice(105, input_md);
            n_rolled_md_ = input_md.submemory_desc(
                {B, H - shift_size, W, C}, {0, 0, 0, 0}
            );
            s_rolled_md_ = input_md.submemory_desc(
                {B, shift_size, W, C}, {0, 0, 0, 0}
            );
            int size = dtype_ == memory::data_type::f32 ? 4 : 2;
            // n_rolled_ = memory(n_md, dc_->get_engine(), x_mod_rolled_.get_data_handle());
            // s_rolled_ = memory(s_md, dc_->get_engine(), x_mod_rolled_.get_data_handle());
            concat_n_ = concat(concat::primitive_desc(
                dc_->get_engine(), 2, {se_md_, sw_md_}
            ));
            concat_s_ = concat(concat::primitive_desc(
                dc_->get_engine(), 2, {ne_md_, nw_md_}
            ));
        } else {
            // x_mod_rolled_ = x_mod_;
        }

        // window partition:
        // N H W C to
        // N Wh H Ww W C to
        // N Wh Ww H W C
        // attention needed:
        // (N Wh Ww H W C)
        x_mod_rolled_6D_md_ = memory::desc(
            {B, n_windows_h, n_windows_w, window_size, window_size, C}, dtype_,
            {H * W * C, window_size * W * C, window_size * C, W * C, C, 1}
        );
        // x_mod_rolled_6D_ = memory(x_mod_rolled_6D_md, dc_->get_engine(), x_mod_rolled_.get_data_handle());
        
        x_mod_windowed_6D_md_ = memory::desc(
            {B, n_windows_h, n_windows_w, window_size, window_size, C}, dtype_,
            memory::format_tag::abcdef
        );
        mm_->notice(108, x_mod_windowed_6D_md_);
        // x_mod_windowed_6D_ = memory(x_mod_windowed_6D_md, dc_->get_engine());
        x_mod_windowed_md_ = memory::desc(
            {B * n_windows, seq_len, C}, dtype_, memory::format_tag::abc
        );
        // x_mod_windowed_ = memory(x_mod_windowed_md, dc_->get_engine(), x_mod_windowed_6D_.get_data_handle());
        window_partition_ = reorder({dc_->get_engine(), x_mod_rolled_6D_md_, dc_->get_engine(), x_mod_windowed_6D_md_});

        // Step #3
        attn_ = new FlashAttention(
            name_ + ".attn", dc_, mm_, dtype_, x_mod_windowed_md_, x_mod_windowed_md_, cyclic_shift_, num_heads, n_kv_heads, max_seq_len, n_windows
        );
        mlp_ = new SwiGLU_FFN(
            name_ + ".mlp", dc_, mm_, dtype_, input_md
        );

        // Step #4
        window_reverse_ = reorder({dc_->get_engine(), x_mod_windowed_6D_md_, dc_->get_engine(), x_mod_rolled_6D_md_});
        
        if (cyclic_shift_) {
            nw_rolled_md_ = input_md.submemory_desc(
                {B, H - shift_size, W - shift_size, C}, {0, 0, 0, 0}
            );
            ne_rolled_md_ = input_md.submemory_desc(
                {B, H - shift_size, shift_size, C}, {0, 0, 0, 0}
            );
            sw_rolled_md_ = input_md.submemory_desc(
                {B, shift_size, W - shift_size, C}, {0, 0, 0, 0}
            );
            se_rolled_md_ = input_md.submemory_desc(
                {B, shift_size, shift_size, C}, {0, 0, 0, 0}
            );
            // nw_rolled_ = memory(nw_rolled_md, dc_->get_engine(), x_mod_rolled_.get_data_handle());
            // ne_rolled_ = memory(ne_rolled_md, dc_->get_engine(), x_mod_rolled_.get_data_handle());
            // sw_rolled_ = memory(sw_rolled_md, dc_->get_engine(), x_mod_rolled_.get_data_handle());
            // se_rolled_ = memory(se_rolled_md, dc_->get_engine(), x_mod_rolled_.get_data_handle());

            n_unrolled_md_ = input_md.submemory_desc(
                {B, shift_size, W, C}, {0, 0, 0, 0}
            );
            s_unrolled_md_ = input_md.submemory_desc(
                {B, H - shift_size, W, C}, {0, 0, 0, 0}
            );
            // n_unrolled_ = memory(n_unrolled_md, dc_->get_engine(), x_mod_.get_data_handle());
            // s_unrolled_ = memory(s_unrolled_md, dc_->get_engine(), x_mod_.get_data_handle());

            concat_n_unroll_ = concat(concat::primitive_desc(
                dc_->get_engine(), 2, {se_rolled_md_, sw_rolled_md_}
            ));
            concat_s_unroll_ = concat(concat::primitive_desc(
                dc_->get_engine(), 2, {ne_rolled_md_, nw_rolled_md_}
            ));
        }

        // Step #5
        gating_ = binary(binary::primitive_desc(
            dc_->get_engine(), algorithm::binary_mul, input_md, adaln_chunked_md_, input_md
        ));
        remcon_ = binary(binary::primitive_desc(
            dc_->get_engine(), algorithm::binary_add, input_md, input_md, input_md
        ));
        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void SwinBlock::forward(memory &input, memory &output, stream &stream, memory &embed, memory &freqs_cos, memory &freqs_sin) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif

        memory embed_tmp = mm_->get_memory(103, embed.get_desc());
        memory adaln_out = mm_->get_memory(107, adaln_out_md_);
        stream.wait();
        swish_copy_kernel(embed, embed_tmp, dtype_);
        adaln_linear_->forward(embed_tmp, adaln_out, stream);
        // stream.wait();
    
        memory x_mod = mm_->get_memory(105, input.get_desc());
        int B = input.get_desc().get_dims()[0];
        int H = input.get_desc().get_dims()[1];
        int W = input.get_desc().get_dims()[2];
        int C = input.get_desc().get_dims()[3];
        auto adaln_out_handle = reinterpret_cast<char*>(adaln_out.get_data_handle());
        int size = dtype_ == memory::data_type::f32 ? 4 : 2;
        memory scale1 = memory(adaln_chunked_md_, dc_->get_engine(), adaln_out_handle);
        memory gate1 = memory(adaln_chunked_md_, dc_->get_engine(), adaln_out_handle + C * size);
        memory scale2 = memory(adaln_chunked_md_, dc_->get_engine(), adaln_out_handle + C * size * 2);
        memory gate2 = memory(adaln_chunked_md_, dc_->get_engine(), adaln_out_handle + C * size * 3);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(scale1, name_ + ".scale1");
        print_mean_std(gate1, name_ + ".gate1");
        print_mean_std(scale2, name_ + ".scale2");
        print_mean_std(gate2, name_ + ".gate2");
        #endif
        // std::cout << "Got adaln_out." << std::endl;
        // print_stats(scale1, dc_->get_engine(), stream);
        // print_stats(gate1, dc_->get_engine(), stream);
        // print_stats(scale2, dc_->get_engine(), stream);
        // print_stats(gate2, dc_->get_engine(), stream);
        
        // Step #1
        stream.wait();
        norm1_->forward(input, x_mod, stream);

        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(x_mod, name_ + ".after_norm1");
        #endif
        // std::cout << "1: " << *reinterpret_cast<uint16_t*>(x_mod.get_data_handle()) << std::endl;
        size_t elem_count = (size_t)B * H * W * C;
        if (dtype_ == memory::data_type::bf16) {
            fused_scale_xmod_inplace<__bf16>(
                reinterpret_cast<__bf16*>(x_mod.get_data_handle()),
                reinterpret_cast<const __bf16*>(scale1.get_data_handle()),
                elem_count, C
            );
        } else {
            fused_scale_xmod_inplace<float>(
                reinterpret_cast<float*>(x_mod.get_data_handle()),
                reinterpret_cast<const float*>(scale1.get_data_handle()),
                elem_count, C
            );
        }
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(x_mod, name_ + ".after_norm1_scale");
        #endif
        // std::cout << "2: " << *reinterpret_cast<uint16_t*>(x_mod.get_data_handle()) << std::endl;
        
        // stream.wait();
        // std::cout << "Got x_mod after step 1." << std::endl;
        // print_stats(x_mod, dc_->get_engine(), stream);
        // output_memory_to_file(x_mod, name_.substr(name_.find_last_of('.') + 1) + ".middle.1.bin");

        memory x_mod_rolled;
        // Step #2
        if (cyclic_shift_) {
            memory nw = memory(nw_md_, dc_->get_engine(), x_mod.get_data_handle());
            memory ne = memory(ne_md_, dc_->get_engine(), reinterpret_cast<char*>(x_mod.get_data_handle()) + C * shift_size_ * size);
            memory sw = memory(sw_md_, dc_->get_engine(), reinterpret_cast<char*>(x_mod.get_data_handle()) + C * shift_size_ * W * size);
            memory se = memory(se_md_, dc_->get_engine(), reinterpret_cast<char*>(x_mod.get_data_handle()) + C * shift_size_ * size + C * shift_size_ * W * size);
            x_mod_rolled = mm_->get_memory(104, input.get_desc());
            memory n_rolled = memory(n_rolled_md_, dc_->get_engine(), x_mod_rolled.get_data_handle());
            memory s_rolled = memory(s_rolled_md_, dc_->get_engine(), reinterpret_cast<char*>(x_mod_rolled.get_data_handle()) + C * W * (H - shift_size_) * size);
            concat_n_.execute(stream, {
                {DNNL_ARG_MULTIPLE_SRC, se}, {DNNL_ARG_MULTIPLE_SRC + 1, sw}, {DNNL_ARG_DST, n_rolled}
            });
            concat_s_.execute(stream, {
                {DNNL_ARG_MULTIPLE_SRC, ne}, {DNNL_ARG_MULTIPLE_SRC + 1, nw}, {DNNL_ARG_DST, s_rolled}
            });
        } else {
            x_mod_rolled = x_mod;
        }
        memory x_mod_rolled_6D(x_mod_rolled_6D_md_, dc_->get_engine(), x_mod_rolled.get_data_handle());
        memory x_mod_windowed_6D = mm_->get_memory(108, x_mod_windowed_6D_md_);
        window_partition_.execute(stream, x_mod_rolled_6D, x_mod_windowed_6D);
        memory x_mod_windowed(x_mod_windowed_md_, dc_->get_engine(), x_mod_windowed_6D.get_data_handle());
         
        stream.wait();
        // std::cout << "3: " << *reinterpret_cast<uint16_t*>(x_mod_windowed.get_data_handle()) << std::endl;
        // stream.wait();
        // std::cout << "Got x_mod_windowed after step 1." << std::endl;
        // print_stats(x_mod_windowed, dc_->get_engine(), stream);
        // output_memory_to_file(x_mod_windowed, name_.substr(name_.find_last_of('.') + 1) + ".middle.2.bin");
        // print_element(x_mod_windowed, {0, 0, 0});
        // print_element(x_mod_windowed, {5, 7, 9});

        // Step #3
        #ifdef FUXI_PERFTEST
        auto start = std::chrono::high_resolution_clock::now();
        #endif
        if (cyclic_shift_) {
            attn_->forward(x_mod_windowed, x_mod_windowed, stream, freqs_cos, freqs_sin, mask_);
        } else {
            attn_->forward(x_mod_windowed, x_mod_windowed, stream, freqs_cos, freqs_sin, nullptr);
        }
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(x_mod_windowed, name_ + ".after_attn_windowed");
        #endif
        #ifdef FUXI_PERFTEST
        auto end = std::chrono::high_resolution_clock::now();
        std::cout << "Time taken for attention: " << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << " ms" << std::endl;

        record_time("Attention", std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count());
        #endif
        // std::cout << "4: " << *reinterpret_cast<uint16_t*>(x_mod_windowed.get_data_handle()) << std::endl;
        // Step #4
        window_reverse_.execute(stream, x_mod_windowed_6D, x_mod_rolled_6D);
        if (cyclic_shift_) {

            memory nw_rolled = memory(nw_rolled_md_, dc_->get_engine(), reinterpret_cast<char*>(x_mod_rolled.get_data_handle()));
            memory ne_rolled = memory(ne_rolled_md_, dc_->get_engine(), reinterpret_cast<char*>(x_mod_rolled.get_data_handle()) + C * (W - shift_size_) * size);
            memory sw_rolled = memory(sw_rolled_md_, dc_->get_engine(), reinterpret_cast<char*>(x_mod_rolled.get_data_handle()) + C * (H - shift_size_) * W * size);
            memory se_rolled = memory(se_rolled_md_, dc_->get_engine(), reinterpret_cast<char*>(x_mod_rolled.get_data_handle()) + C * (H - shift_size_) * W * size + C * (W - shift_size_) * size);

            memory n_unrolled = memory(n_unrolled_md_, dc_->get_engine(), reinterpret_cast<char*>(x_mod.get_data_handle()));
            memory s_unrolled = memory(s_unrolled_md_, dc_->get_engine(), reinterpret_cast<char*>(x_mod.get_data_handle()) + C * shift_size_ * W * size);

            concat_n_unroll_.execute(stream, {
                {DNNL_ARG_MULTIPLE_SRC, se_rolled}, {DNNL_ARG_MULTIPLE_SRC + 1, sw_rolled}, {DNNL_ARG_DST, n_unrolled}
            });
            concat_s_unroll_.execute(stream, {
                {DNNL_ARG_MULTIPLE_SRC, ne_rolled}, {DNNL_ARG_MULTIPLE_SRC + 1, nw_rolled}, {DNNL_ARG_DST, s_unrolled}
            });
        }

        // stream.wait();
        // std::cout << "Got x_attn." << std::endl;
        // print_stats(x_mod, dc_->get_engine(), stream);
        // output_memory_to_file(x_mod, name_.substr(name_.find_last_of('.') + 1) + ".middle.3.bin");

        // Step #5
        if (dtype_ == memory::data_type::bf16) {
            fused_gated_residual<__bf16>(
                reinterpret_cast<const __bf16*>(input.get_data_handle()),
                reinterpret_cast<const __bf16*>(x_mod.get_data_handle()),
                reinterpret_cast<const __bf16*>(gate1.get_data_handle()),
                reinterpret_cast<__bf16*>(output.get_data_handle()),
                elem_count, C
            );
        } else {
            fused_gated_residual<float>(
                reinterpret_cast<const float*>(input.get_data_handle()),
                reinterpret_cast<const float*>(x_mod.get_data_handle()),
                reinterpret_cast<const float*>(gate1.get_data_handle()),
                reinterpret_cast<float*>(output.get_data_handle()),
                elem_count, C
            );
        }
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(output, name_ + ".after_residual1");
        #endif
        // std::cout << "5: " << *reinterpret_cast<uint16_t*>(x_mod.get_data_handle()) << std::endl;
        // stream.wait();
        // std::cout << "Got x after step 1." << std::endl;
        // std::cout << "Input / x_mod / output: " << std::endl;
        // print_stats(input, dc_->get_engine(), stream);
        // print_stats(x_mod, dc_->get_engine(), stream);
        // print_stats(output, dc_->get_engine(), stream);
        // output_memory_to_file(output, name_.substr(name_.find_last_of('.') + 1) + ".middle.4.bin");

        // Step #1
        stream.wait();
        norm2_->forward(output, x_mod, stream);
        if (dtype_ == memory::data_type::bf16) {
            fused_scale_xmod_inplace<__bf16>(
                reinterpret_cast<__bf16*>(x_mod.get_data_handle()),
                reinterpret_cast<const __bf16*>(scale2.get_data_handle()),
                elem_count, C
            );
        } else {
            fused_scale_xmod_inplace<float>(
                reinterpret_cast<float*>(x_mod.get_data_handle()),
                reinterpret_cast<const float*>(scale2.get_data_handle()),
                elem_count, C
            );
        }
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(x_mod, name_ + ".after_norm2_scale");
        #endif
        // std::cout << "6: " << *reinterpret_cast<uint16_t*>(x_mod.get_data_handle()) << std::endl;
        // stream.wait();
        // std::cout << "Got x_mod after step 2." << std::endl;
        // print_stats(x_mod, dc_->get_engine(), stream);
        // output_memory_to_file(x_mod, name_.substr(name_.find_last_of('.') + 1) + ".middle.5.bin");

        // Step #3
        #ifdef FUXI_PERFTEST
        start = std::chrono::high_resolution_clock::now();
        #endif
        mlp_->forward(x_mod, x_mod, stream);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(x_mod, name_ + ".after_mlp");
        #endif
        #ifdef FUXI_PERFTEST
        end = std::chrono::high_resolution_clock::now();
        std::cout << "Time taken for MLP: " << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << " ms" << std::endl;
        
        record_time("MLP", std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count());
        #endif
        // std::cout << "7: " << *reinterpret_cast<uint16_t*>(x_mod.get_data_handle()) << std::endl;
        // stream.wait();
        // std::cout << "Got x_mlp after step 2." << std::endl;
        // print_stats(x_mod, dc_->get_engine(), stream);
        // output_memory_to_file(x_mod, name_.substr(name_.find_last_of('.') + 1) + ".middle.6.bin");

        // Step #5
        if (dtype_ == memory::data_type::bf16) {
            fused_gated_residual<__bf16>(
                reinterpret_cast<const __bf16*>(output.get_data_handle()),
                reinterpret_cast<const __bf16*>(x_mod.get_data_handle()),
                reinterpret_cast<const __bf16*>(gate2.get_data_handle()),
                reinterpret_cast<__bf16*>(output.get_data_handle()),
                elem_count, C
            );
        } else {
            fused_gated_residual<float>(
                reinterpret_cast<const float*>(output.get_data_handle()),
                reinterpret_cast<const float*>(x_mod.get_data_handle()),
                reinterpret_cast<const float*>(gate2.get_data_handle()),
                reinterpret_cast<float*>(output.get_data_handle()),
                elem_count, C
            );
        }
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(output, name_ + ".after_residual2");
        #endif
        // std::cout << "8: " << *reinterpret_cast<uint16_t*>(x_mod.get_data_handle()) << std::endl;
        stream.wait();
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}