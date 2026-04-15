#include "models.h"
// #include "utils.hpp"

template <typename T>
inline float tr_to_f32(T v);

template <>
inline float tr_to_f32<float>(float v) { return v; }

template <>
inline float tr_to_f32<__bf16>(__bf16 v) { return bf16_to_f32_fast(v); }

template <typename T>
inline T tr_from_f32(float v);

template <>
inline float tr_from_f32<float>(float v) { return v; }

template <>
inline __bf16 tr_from_f32<__bf16>(float v) { return f32_to_bf16_fast(v); }

template <typename T>
void add_out_kernel(const T* a, const T* b, T* out, size_t n) {
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; ++i) {
        out[i] = tr_from_f32<T>(tr_to_f32<T>(a[i]) + tr_to_f32<T>(b[i]));
    }
}

template <typename T>
void add_inplace_kernel(T* dst, const T* src, size_t n) {
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; ++i) {
        dst[i] = tr_from_f32<T>(tr_to_f32<T>(dst[i]) + tr_to_f32<T>(src[i]));
    }
}

Transformer::Transformer(std::string name, DataController *dc, MemoryManager *mm, memory::data_type dtype,
    memory::desc input_md, memory::desc output_md, std::unordered_map<std::string, memory::desc> conds_mds,
    int in_frames, int out_frames,
    int hidden_dim, int upper_chans, std::vector<int> image_size,
    int window_size, int patch_size, std::vector<int> depths, int num_heads,
    int n_kv_heads, int embed_dim, std::vector<std::string> embed_types, int embed_freq)
: ModuleBase(name, dc, mm, dtype) {
    try {
        if (embed_dim == -1) {
            embed_dim = hidden_dim;
        }

        // in_frames_ = in_frames;
        // out_frames_ = out_frames;

        embed_types_ = embed_types;

        std::vector<int> input_size = {image_size[0] / patch_size, image_size[1] / patch_size};
        int max_seq_len = input_size[0] * input_size[1];

        auto input_dims = input_md.get_dims();
        int N = input_dims[0];
        int T = 1;
        int C = input_dims[1];
        int H = input_dims[2];
        int W = input_dims[3];

        h_md_ = memory::desc(
            {N * T, H / patch_size, W / patch_size, hidden_dim}, dtype_, memory::format_tag::abcd
        );
        h_nchw_md_ = memory::desc(
            {N * T, hidden_dim, H / patch_size, W / patch_size}, dtype_, memory::format_tag::acdb
        );
        
        mm_->notice(10, h_md_, MemoryTier::HBM);
        mm_->notice(11, h_md_);
        // h_ = memory(h_md, dc_->get_engine());
        // h0_ = memory(h_md, dc_->get_engine());
        // h_nchw_ = memory(h_nchw_md, dc_->get_engine(), h_.get_data_handle());
        patch_embed_ = new CubeEmbed(name_ + ".patch_embed", dc_, mm_, dtype_,
            input_md, h_md_, patch_size);

        auto const_md_it = conds_mds.find("const");
        has_const_ = const_md_it != conds_mds.end();
        if (has_const_) {
            auto const_md = const_md_it->second;
            auto const_dims = const_md.get_dims();
            int Nc = const_dims[0];
            int Cc = const_dims[1];
            int Hc = const_dims[2];
            int Wc = const_dims[3];
            const_out_md_ = memory::desc(
                {Nc, Hc / patch_size, Wc / patch_size, hidden_dim}, dtype_, memory::format_tag::abcd
            );
            // const_embed_out_ = memory(const_out_md_, dc_->get_engine());
            mm_->notice(107, const_out_md_);
            const_embed_ = new PatchEmbed(name_ + ".const_embed", dc_, mm_, dtype_,
            const_md, const_out_md_, patch_size);

            const_add_ = binary(binary::primitive_desc(
                dc_->get_engine(), algorithm::binary_add, h_md_, const_out_md_, h_md_
            ));
        }

        auto embed_out_dims = conds_mds.begin()->second.get_dims();
        embed_out_dims[1] = embed_dim;
        embed_out_md_ = memory::desc(embed_out_dims, dtype_, memory::format_tag::ab);
        // embed_tmp_ = memory(embed_out_md, dc_->get_engine());
        // embed_ = memory(embed_out_md, dc_->get_engine());
        mm_->notice(12, embed_out_md_);
        mm_->notice(107, embed_out_md_);
        // memset(embed_.get_data_handle(), 0, embed_.get_desc().get_size());
        for (auto it = embed_types.begin(); it != embed_types.end(); it++) {
            auto name = *it;
            auto md = conds_mds[name];
            embeds_.insert({name, new TimestepEmbed(
                name_ + "." + name + "_embed", dc_, mm_, dtype_, md, embed_out_md_, embed_freq, (name == "hour") || (name == "doy")
            )});
        }
        embed_add_ = binary(binary::primitive_desc(
            dc_->get_engine(), algorithm::binary_add, embed_out_md_, embed_out_md_, embed_out_md_
        ));
        embed_4D_md_ = memory::desc({embed_out_dims[0], 1, 1, embed_out_dims[1]}, dtype_, memory::format_tag::abcd);
        // embed_4D_ = memory(embed_4D_md, dc_->get_engine(), embed_.get_data_handle());

        memory::desc freqs_cis_md(
            {1, max_seq_len, 1, hidden_dim / num_heads / 2}, memory::data_type::f32, memory::format_tag::abcd
        );
        freqs_cos_ = memory(freqs_cis_md, dc_->get_engine());
        freqs_sin_ = memory(freqs_cis_md, dc_->get_engine());

        float *cos_handle = reinterpret_cast<float*>(freqs_cos_.get_data_handle());
        float *sin_handle = reinterpret_cast<float*>(freqs_sin_.get_data_handle());

        // precompute freqs_cis
        int head_dim = hidden_dim / num_heads;
        for (int i = 0; i < max_seq_len; i++) {
            float t = float(i) / 6.25f;
            int i_offset = i * head_dim / 2;
            for (int j = 0; j < head_dim / 2; j++) {
                float inv_freq = 1.0f / powf(10000, 2.0f * float(j) / (float)head_dim);
                cos_handle[i_offset + j] = cosf(t * inv_freq);
                sin_handle[i_offset + j] = sinf(t * inv_freq);
            }
        }

        depth_ = 0;
        for (int i = 0; i < depths.size(); i++) {
            depth_ += depths[i];
        }
        for (int i = 0; i < depth_; i++) {
            layers_.push_back(new SwinBlock(
                name_ + ".layers." + std::to_string(i), dc_, mm_, dtype_, h_md_, h_md_, embed_4D_md_, num_heads, window_size, i % 2 ? window_size / 2 : 0, n_kv_heads, embed_dim
            ));
        }

        // memory::desc output_nhwc_md = memory::desc(output_md.get_dims(), dtype_, memory::format_tag::acdb);
        // output_nhwc_ = memory(output_nhwc_md, dc_->get_engine());
        // reorder_output_ = reorder({dc_->get_engine(), output_nhwc_md, dc_->get_engine(), output_md});
        int lower_chans = C - upper_chans;
        norm_layer_ = new AdaLN(
            name_ + ".norm_layer", dc_, mm_, dtype_, h_md_, embed_4D_md_
        );
        h_add_ = binary(binary::primitive_desc(
            dc_->get_engine(), algorithm::binary_add, h_md_, h_md_, h_md_
        ));
        pred_layer_ = new DoubleDeconvHead(
            name_ + ".pred_layer", dc_, mm_, dtype_, h_nchw_md_, output_md, upper_chans * out_frames, lower_chans * out_frames, patch_size
        );
        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void Transformer::forward(memory &input, memory &output, stream &stream,
    std::unordered_map<std::string, memory> conds, memory *prev_input) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        output_memory_to_file(input, "input.bin");
        #endif
        #ifdef FUXI_PERFTEST
        auto start2 = std::chrono::high_resolution_clock::now();
        #endif
        memory h = mm_->get_memory(10, h_md_);
        memory h0 = mm_->get_memory(11, h_md_);
        patch_embed_->forward(input, h0, stream);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(h0, name_ + ".after_patch_embed");
        #endif
        #ifdef FUXI_PERFTEST
        auto end2 = std::chrono::high_resolution_clock::now();
        // std::cout << "Time taken for pred_layer: " << std::chrono::duration<double, std::milli>(end - start).count() << " ms" << std::endl;
        record_time("Patch Embed", std::chrono::duration_cast<std::chrono::milliseconds>(end2 - start2).count());
        #endif
        #ifdef FUXI_VERBOSE
        output_memory_to_file(h0, "after_patch_embed.bin");
        #endif
        #ifdef FUXI_PERFTEST
        auto start3 = std::chrono::high_resolution_clock::now();
        #endif
        memory const_embed_out = mm_->get_memory(107, const_out_md_);
        if (has_const_) {
            const_embed_->forward(conds["const"], const_embed_out, stream);
        }
        size_t h_elem = static_cast<size_t>(h_md_.get_dims()[0]) * h_md_.get_dims()[1] * h_md_.get_dims()[2] * h_md_.get_dims()[3];
        if (dtype_ == memory::data_type::bf16) {
            add_out_kernel<__bf16>(
                reinterpret_cast<const __bf16*>(h0.get_data_handle()),
                reinterpret_cast<const __bf16*>(const_embed_out.get_data_handle()),
                reinterpret_cast<__bf16*>(h.get_data_handle()),
                h_elem
            );
        } else {
            add_out_kernel<float>(
                reinterpret_cast<const float*>(h0.get_data_handle()),
                reinterpret_cast<const float*>(const_embed_out.get_data_handle()),
                reinterpret_cast<float*>(h.get_data_handle()),
                h_elem
            );
        }
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        if (has_const_) {
            print_mean_std(const_embed_out, name_ + ".const_embed_out");
        }
        print_mean_std(h, name_ + ".after_const_add");
        #endif

        #ifdef FUXI_PERFTEST
        auto end3 = std::chrono::high_resolution_clock::now();
        // std::cout << "Time taken for pred_layer: " << std::chrono::duration<double, std::milli>(end - start).count() << " ms" << std::endl;
        record_time("Const Embed", std::chrono::duration_cast<std::chrono::milliseconds>(end3 - start3).count());
        #endif
        // stream.wait();
        // std::cout << "Got h." << std::endl;
        // print_stats(h_, dc_->get_engine(), stream);
        #ifdef FUXI_VERBOSE
        stream.wait();
        output_memory_to_file(h, "h_start.bin");
        output_memory_to_file(const_embed_out, "const_embed_out.bin");
        #endif
        #ifdef FUXI_PERFTEST
        auto start4 = std::chrono::high_resolution_clock::now();
        #endif
        memory embed_tmp = mm_->get_memory(107, embed_out_md_);
        memory embed = mm_->get_memory(12, embed_out_md_);
        memset(embed.get_data_handle(), 0, embed.get_desc().get_size());
        for (auto it = embed_types_.begin(); it != embed_types_.end(); it++) {
            embeds_[*it]->forward(conds[*it], embed_tmp, stream);
            size_t embed_elem = static_cast<size_t>(embed_out_md_.get_dims()[0]) * embed_out_md_.get_dims()[1];
            if (dtype_ == memory::data_type::bf16) {
                add_inplace_kernel<__bf16>(
                    reinterpret_cast<__bf16*>(embed.get_data_handle()),
                    reinterpret_cast<const __bf16*>(embed_tmp.get_data_handle()),
                    embed_elem
                );
            } else {
                add_inplace_kernel<float>(
                    reinterpret_cast<float*>(embed.get_data_handle()),
                    reinterpret_cast<const float*>(embed_tmp.get_data_handle()),
                    embed_elem
                );
            }
            
            // stream.wait();
            // std::cout << "Got embed after embed_type: " << *it << "." << std::endl;
            // print_stats(embed_, dc_->get_engine(), stream);

        }
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(embed, name_ + ".embed_sum");
        #endif
        #ifdef FUXI_PERFTEST
        auto end4 = std::chrono::high_resolution_clock::now();
        // std::cout << "Time taken for pred_layer: " << std::chrono::duration<double, std::milli>(end - start).count() << " ms" << std::endl;
        record_time("Acquire Embed", std::chrono::duration_cast<std::chrono::milliseconds>(end4 - start4).count());
        record_memory_usage("Acquire Embed");
        #endif
        #ifdef FUXI_VERBOSE
        stream.wait();
        // std::cout << "Got embed." << std::endl;
        print_stats(embed, dc_->get_engine(), stream);
        output_memory_to_file(embed, "embed.bin");
        #endif
        
        memory embed_4D(embed_4D_md_, dc_->get_engine(), embed.get_data_handle());
        for (int i = 0; i < depth_; i++) {
            #ifdef FUXI_PERFTEST
            auto start = std::chrono::high_resolution_clock::now();
            #endif
            layers_[i]->forward(h, h, stream, embed_4D, freqs_cos_, freqs_sin_);
            #ifdef FUXI_STD_DEBUG
            stream.wait();
            print_mean_std(h, name_ + ".after_block_" + std::to_string(i));
            #endif

            #ifdef FUXI_VERBOSE
            std::cout << "Got h after block " << i << "." << std::endl;
            print_stats(h, dc_->get_engine(), stream);
            output_memory_to_file(h, "h_" + std::to_string(i) + ".bin");
            #endif

            #ifdef FUXI_PERFTEST
            auto end = std::chrono::high_resolution_clock::now();
            std::cout << "Time taken for block " << i << ": " << std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count() << " ms" << std::endl;
            record_time("Swin Block", std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count());
            record_memory_usage("Swin Block");
            #endif
        
        }
        #ifdef FUXI_PERFTEST
        auto start5 = std::chrono::high_resolution_clock::now();
        #endif
        norm_layer_->forward(h, h, embed_4D, stream);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(h, name_ + ".after_norm_layer");
        #endif
        #ifdef FUXI_PERFTEST
        auto end5 = std::chrono::high_resolution_clock::now();
        // std::cout << "Time taken for pred_layer: " << std::chrono::duration<double, std::milli>(end - start).count() << " ms" << std::endl;
        record_time("Norm Layer", std::chrono::duration_cast<std::chrono::milliseconds>(end5 - start5).count());
        record_memory_usage("Norm Layer");
        #endif
        #ifdef FUXI_VERBOSE
        std::cout << "Got h after norm." << std::endl;
        print_stats(h, dc_->get_engine(), stream);
        output_memory_to_file(h, "h_after_norm.bin");
        #endif

        if (dtype_ == memory::data_type::bf16) {
            add_inplace_kernel<__bf16>(
                reinterpret_cast<__bf16*>(h.get_data_handle()),
                reinterpret_cast<const __bf16*>(h0.get_data_handle()),
                h_elem
            );
        } else {
            add_inplace_kernel<float>(
                reinterpret_cast<float*>(h.get_data_handle()),
                reinterpret_cast<const float*>(h0.get_data_handle()),
                h_elem
            );
        }
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(h, name_ + ".after_final_residual");
        #endif

        #ifdef FUXI_VERBOSE
        stream.wait();
        std::cout << "Got final h!" << std::endl;
        print_stats(h, dc_->get_engine(), stream);
        output_memory_to_file(h, "h_final.bin");
        #endif

        #ifdef FUXI_PERFTEST
        auto start = std::chrono::high_resolution_clock::now();
        #endif
        memory h_nchw = memory(h_nchw_md_, dc_->get_engine(), h.get_data_handle());
        pred_layer_->forward(h_nchw, output, stream);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(output, name_ + ".after_pred_layer");
        #endif
        #ifdef FUXI_PERFTEST
        auto end = std::chrono::high_resolution_clock::now();
        std::cout << "Time taken for pred_layer: " << std::chrono::duration<double, std::milli>(end - start).count() << " ms" << std::endl;
        record_time("Pred Layer", std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count());
        record_memory_usage("Pred Layer");
        #endif
        // reorder_output_.execute(stream, {
        //     {DNNL_ARG_SRC, output_nhwc_}, {DNNL_ARG_DST, output}
        // });
        stream.wait();
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}