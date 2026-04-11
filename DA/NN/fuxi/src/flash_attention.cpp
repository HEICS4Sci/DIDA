#include "models.h"
#include <omp.h>

// 手写RoPE，不使用oneDNN
// 假设 shape: batch=1, seq_len=80000, num_heads=24, head_dim=64
// 注意：Python 的 unbind(-1) 配合 reshape(..., -1, 2) 
// 意味着在内存中：[r, i, r, i, r, i ...] 是交替排列的
void apply_rope_custom(
    float* q,          // [N, H, D]
    float* k,          // [N, H, D]
    const float* cos,  // [N, 1, D/2]
    const float* sin,  // [N, 1, D/2]
    int seq_len, 
    int num_heads, 
    int head_dim) 
{
    int half_dim = head_dim / 2;

    // 使用 OpenMP 开启多核并行，这在 36 核机器上是质变
    #pragma omp parallel for collapse(2)
    for (int n = 0; n < seq_len; ++n) {
        for (int h = 0; h < num_heads; ++h) {
            
            // 每一个 Head 的处理逻辑
            int base_idx = n * num_heads * head_dim + h * head_dim;
            int freq_idx = n * half_dim; // freqs_cos 形状是 [N, 1, D/2]

            // 建议使用 SIMD 优化（编译器通常能自动向量化这段）
            #pragma omp simd
            for (int d = 0; d < half_dim; ++d) {
                // 1. 定位数据 (交替布局: r = 2d, i = 2d+1)
                float qr = q[base_idx + 2 * d];
                float qi = q[base_idx + 2 * d + 1];
                float kr = k[base_idx + 2 * d];
                float ki = k[base_idx + 2 * d + 1];

                float c = cos[freq_idx + d];
                float s = sin[freq_idx + d];

                // 2. 执行旋转复数乘法
                // q_out_r = qr * c - qi * s
                // q_out_i = qr * s + qi * c
                q[base_idx + 2 * d]     = qr * c - qi * s;
                q[base_idx + 2 * d + 1] = qr * s + qi * c;

                k[base_idx + 2 * d]     = kr * c - ki * s;
                k[base_idx + 2 * d + 1] = kr * s + ki * c;
            }
        }
    }
}

/**
 * @brief 执行 Scale (1/sqrt(dim)) 和可选的 Mask 加法
 * @param dst_ptr 已偏移到 [w, h, 0, 0] 的当前头得分矩阵
 * @param mask_ptr Mask 的基地址 [W, 1, S, S]，可为 nullptr
 */
template<typename T>
void apply_scale_mask_impl(
    void* dst_ptr,
    const void* mask_ptr,
    int w_idx, int S, int dim) 
{
    T* dst = static_cast<T*>(dst_ptr);
    const float scale = 1.0f / std::sqrt(static_cast<float>(dim));

    if (mask_ptr == nullptr) {
        // --- 路径 1：仅执行 Scaling (无 Mask) ---
        for (int i = 0; i < S; ++i) {
            size_t row_offset = size_t(i) * S;
            #pragma omp simd
            for (int j = 0; j < S; ++j) {
                size_t idx = row_offset + j;
                if constexpr (std::is_same<T, uint16_t>::value) {
                    float res = bf16_to_f32_fast(dst[idx]) * scale;
                    uint32_t res_bits = *reinterpret_cast<uint32_t*>(&res);
                    dst[idx] = static_cast<uint16_t>(res_bits >> 16);
                } else {
                    dst[idx] *= scale;
                }
            }
        }
    } else {
        // --- 路径 2：执行 Scaling + Mask ---
        const T* mask_base = static_cast<const T*>(mask_ptr);
        size_t mask_offset = size_t(w_idx) * S * S;

        for (int i = 0; i < S; ++i) {
            size_t row_offset = size_t(i) * S;
            #pragma omp simd
            for (int j = 0; j < S; ++j) {
                size_t idx = row_offset + j;
                if constexpr (std::is_same<T, uint16_t>::value) {
                    float d_val = bf16_to_f32_fast(dst[idx]);
                    float m_val = bf16_to_f32_fast(mask_base[mask_offset + idx]);
                    float res = (d_val * scale) + m_val;
                    uint32_t res_bits = *reinterpret_cast<uint32_t*>(&res);
                    dst[idx] = static_cast<uint16_t>(res_bits >> 16);
                } else {
                    dst[idx] = (dst[idx] * scale) + static_cast<float>(mask_base[mask_offset + idx]);
                }
            }
        }
    }
}

// 统一入口保持不变
void apply_mask_fast(
    void* dst,
    const void* mask,
    int w_idx, int S, int dim,
    dnnl::memory::data_type dt)
{
    if (dt == dnnl::memory::data_type::f32) {
        apply_scale_mask_impl<float>(dst, mask, w_idx, S, dim);
    } else if (dt == dnnl::memory::data_type::bf16) {
        apply_scale_mask_impl<uint16_t>(dst, mask, w_idx, S, dim);
    } else {
        throw std::runtime_error("Unsupported data type in apply_mask_fast");
    }
}

FlashAttention::FlashAttention(std::string name, DataController *dc, MemoryManager *mm, memory::data_type dtype,
    memory::desc input_md, memory::desc output_md, bool use_mask, int n_heads,
int n_kv_heads, int max_seq_len, int n_windows) : ModuleBase(name, dc, mm, dtype) {
    try {
        n_heads_ = n_heads;
        if (n_kv_heads == -1) {
            n_kv_heads = n_heads;
        }
        int dim = input_md.get_dims()[2];
        int bsz = input_md.get_dims()[0];
        int seq_len = input_md.get_dims()[1];
        int n_groups = n_heads / n_kv_heads;
        int head_dim = dim / n_heads;
        head_dim_ = head_dim;
        auto dims = input_md.get_dims();
        dims[2] = n_heads * head_dim;
        // q_md: bsz_real * n_windows, seq_len, n_groups * n_kv_heads * head_dim
        q_md_ = memory::desc(dims, dtype_, memory::format_tag::abc);
        dims[2] = n_kv_heads * head_dim;
        kv_md_ = memory::desc(dims, dtype_, memory::format_tag::abc);
        wq_ = new Linear(name_ + ".wq", dc_, mm_, dtype_, input_md, q_md_, false);
        wk_ = new Linear(name_ + ".wk", dc_, mm_, dtype_, input_md, kv_md_, false);
        wv_ = new Linear(name_ + ".wv", dc_, mm_, dtype_, input_md, kv_md_, false);
        wo_ = new Linear(name_ + ".wo", dc_, mm_, dtype_, q_md_, output_md, false);
        // q_ = memory(q_md, dc_->get_engine());
        // o_ = memory(q_md, dc_->get_engine());
        // k_ = memory(kv_md, dc_->get_engine());
        // v_ = memory(kv_md, dc_->get_engine());
        mm_->notice(103, q_md_);
        mm_->notice(106, q_md_);
        // mm_->notice(106, q_md_);
        mm_->notice(104, kv_md_);
        mm_->notice(105, kv_md_);

        // reorder to f32
        q_f32_md_ = memory::desc(q_md_.get_dims(), memory::data_type::f32, q_md_.get_strides());
        k_f32_md_ = memory::desc(kv_md_.get_dims(), memory::data_type::f32, kv_md_.get_strides());
            
        if (dtype_ == memory::data_type::bf16) {
            reorder_q1_ = reorder({dc_->get_engine(), q_md_, dc_->get_engine(), q_f32_md_});
            reorder_k1_ = reorder({dc_->get_engine(), kv_md_, dc_->get_engine(), k_f32_md_});
            // q_f32_ = memory(q_f32_md, dc_->get_engine());
            // k_f32_ = memory(k_f32_md, dc_->get_engine());
            // q2_f32_ = memory(q_f32_md, dc_->get_engine());
            // k2_f32_ = memory(k_f32_md, dc_->get_engine());
            mm_->notice(106, q_f32_md_);
            mm_->notice(102, k_f32_md_);
            mm_->notice(100, q_f32_md_);
            mm_->notice(101, k_f32_md_);
        } else if (dtype_ == memory::data_type::f32) {
            // q_f32_ = q_;
            // k_f32_ = k_;
            mm_->notice(100, q_md_);
            mm_->notice(101, kv_md_);
            // q2_f32_ = memory(q_md, dc_->get_engine());
            // k2_f32_ = memory(kv_md, dc_->get_engine());
        } else {
            throw std::runtime_error("Unsupported datatype");
        }

        // apply_rotary_emb, input: 4D, bsz, seq_len, -1, head_dim
        int n_seqs = max_seq_len / seq_len;
        int new_bsz = max_seq_len == -1 ? bsz : bsz / n_seqs;
        int new_seq_len = max_seq_len == -1 ? seq_len : seq_len * n_seqs;

        memory::desc freq_cis_md({1, new_seq_len, 1, head_dim / 2}, memory::data_type::f32, memory::format_tag::abcd);

        // Step #4
        reorder_q2_ = reorder({
            dc_->get_engine(), q_f32_md_, dc_->get_engine(), q_md_
        });
        reorder_k2_ = reorder({
            dc_->get_engine(), k_f32_md_, dc_->get_engine(), kv_md_
        });

        // View #3, 6D
        // physical layout: bsz, n_windows, seq_len, n_groups, n_kv_heads, head_dim (adbce)
        // logical layout: bsz, n_windows, n_groups, n_kv_heads, seq_len, head_dim (abcde)

        // 6D is not good for jit. changed to 4D
        // 实际上这里忽略了n_groups不为1的情况，如果遇到需要特殊处理

        qvo_divided_md_ = memory::desc({bsz, n_heads, seq_len, head_dim}, dtype_, memory::format_tag::acbd);
        qvo_attn_md_ = memory::desc({bsz, n_heads, seq_len, head_dim}, dtype_, memory::format_tag::abcd);
        reorder_qv_attn_ = reorder({dc_->get_engine(), qvo_divided_md_, dc_->get_engine(), qvo_attn_md_});
        reorder_o_attn_ = reorder({dc_->get_engine(), qvo_attn_md_, dc_->get_engine(), qvo_divided_md_});

        k_divided_md_ = memory::desc({bsz, n_heads, head_dim, seq_len}, dtype_, memory::format_tag::adbc);
        k_attn_md_ = memory::desc({bsz, n_heads, head_dim, seq_len}, dtype_, memory::format_tag::abcd);
        reorder_k_attn_ = reorder({dc_->get_engine(), k_divided_md_, dc_->get_engine(), k_attn_md_});

        // 作为转置的buffer
        mm_->notice(100, qvo_attn_md_);
        mm_->notice(101, k_attn_md_);
        mm_->notice(102, qvo_attn_md_);
        mm_->notice(103, qvo_attn_md_);

        int max_threads = omp_get_max_threads();
        // qkt buffer，每个线程一份
        qkt_md_ = memory::desc({max_threads, seq_len, seq_len}, dtype_, memory::format_tag::abc);
        mm_->notice(104, qkt_md_);

        auto kdnn_dt = dtype_ == memory::data_type::f32 ? KDNN::Element::TypeT::F32 : KDNN::Element::TypeT::BF16;
        auto qkt_info = KDNN::TensorInfo({(unsigned long)seq_len, (unsigned long)seq_len}, KDNN::Element::Type(kdnn_dt), KDNN::Layout::AB);
        
        for (int i = 0; i < max_threads; i++) {
            softmax_.push_back(KDNN::SoftmaxLayerFWD(
                qkt_info, qkt_info, 1, KDNN::SoftmaxAlgorithmKind::SOFTMAX
            ));
        }

        #ifdef FUXI_VERBOSE
        std::cout << "Finished initializing module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when initializing module " << name_ << " : " << e.what() << std::endl;
    }
}

void FlashAttention::forward(memory &input, memory &output, stream &stream, memory &freqs_cos, memory &freqs_sin, memory *mask) {
    try {
        #ifdef FUXI_VERBOSE
        std::cout << "Starts forwarding module " << name_ << std::endl;
        #endif
        memory q = mm_->get_memory(103, q_md_);
        memory k = mm_->get_memory(104, kv_md_);
        memory v = mm_->get_memory(105, kv_md_);
        // Step #1: generate qkv
        wq_->forward(input, q, stream);
        wk_->forward(input, k, stream);
        wv_->forward(input, v, stream);
        memory q_f32;
        memory k_f32;

        // Step #2: reorder to f32
        if (dtype_ == memory::data_type::bf16) {
            q_f32 = mm_->get_memory(106, q_f32_md_);
            k_f32 = mm_->get_memory(102, k_f32_md_);
            reorder_q1_.execute(stream, q, q_f32);
            reorder_k1_.execute(stream, k, k_f32);
        } else {
            q_f32 = q;
            k_f32 = k;
        }

        // Step 3: RoPE
        stream.wait();
        apply_rope_custom(
            reinterpret_cast<float*>(q_f32.get_data_handle()),
            reinterpret_cast<float*>(k_f32.get_data_handle()),
            reinterpret_cast<const float*>(freqs_cos.get_data_handle()),
            reinterpret_cast<const float*>(freqs_sin.get_data_handle()),
            q_md_.get_dims()[0] * q_md_.get_dims()[1], n_heads_, head_dim_
        );

        // Step #4 reorder back to dtype
        if (dtype_ == memory::data_type::bf16) {
            reorder_q2_.execute(stream, q_f32, q);
            reorder_k2_.execute(stream, k_f32, k);
        }

        // qkv转置到128x24x...
        memory q_view(qvo_divided_md_, dc_->get_engine(), q.get_data_handle());
        memory k_view(k_divided_md_, dc_->get_engine(), k.get_data_handle());
        memory v_view(qvo_divided_md_, dc_->get_engine(), v.get_data_handle());
        memory q_attn = mm_->get_memory(100, qvo_attn_md_);
        memory k_attn = mm_->get_memory(101, k_attn_md_);
        memory v_attn = mm_->get_memory(102, qvo_attn_md_);
        memory o_attn = mm_->get_memory(103, qvo_attn_md_);

        reorder_qv_attn_.execute(stream, q_view, q_attn);
        reorder_k_attn_.execute(stream, k_view, k_attn);
        reorder_qv_attn_.execute(stream, v_view, v_attn);

        // qkt buffer
        memory qkt = mm_->get_memory(104, qkt_md_);

        // 并行区
        auto dims = qvo_attn_md_.get_dims();
        size_t tasks = dims[0] * dims[1];
        size_t seq_len = dims[2];
        size_t dim = dims[3];
        size_t size = dtype_ == memory::data_type::f32 ? 4 : 2;

        unsigned char *q_base = reinterpret_cast<unsigned char *>(q_attn.get_data_handle());
        unsigned char *k_base = reinterpret_cast<unsigned char *>(k_attn.get_data_handle());
        unsigned char *v_base = reinterpret_cast<unsigned char *>(v_attn.get_data_handle());
        unsigned char *o_base = reinterpret_cast<unsigned char *>(o_attn.get_data_handle());
        size_t qkvo_task_stride = seq_len * dim;
        stream.wait();

        void *mask_ptr = mask == nullptr ? nullptr : mask->get_data_handle();
        
        #pragma omp parallel 
        {
            int nthreads = omp_get_num_threads();
            int tid = omp_get_thread_num();
            int tasks_per_thread = (tasks + nthreads - 1) / nthreads;
            int task_start = tid * tasks_per_thread;
            int task_end = std::min((tid + 1) * tasks_per_thread, (int)tasks);

            if (dtype_ == memory::data_type::f32) {
                // 缓存块
                float *qkt_buffer = reinterpret_cast<float *>(qkt.get_data_handle()) + seq_len * seq_len * tid;
                for (int t = task_start; t < task_end; t++) {
                    const float *q_ptr = reinterpret_cast<const float *>(q_base + size * qkvo_task_stride * t);
                    const float *k_ptr = reinterpret_cast<const float *>(k_base + size * qkvo_task_stride * t);
                    const float *v_ptr = reinterpret_cast<const float *>(v_base + size * qkvo_task_stride * t);
                    float *o_ptr = reinterpret_cast<float *>(o_base + size * qkvo_task_stride * t);

                    // QK^T
                    cblas_sgemm(
                        CblasRowMajor, CblasNoTrans, CblasNoTrans,
                        seq_len, seq_len, dim,
                        1.0f, q_ptr, dim, k_ptr, seq_len, 0.0f, qkt_buffer, seq_len
                    );

                    // 除以sqrt(d)，加mask
                    apply_mask_fast(qkt_buffer, mask_ptr, t / dims[1], seq_len, dim, dtype_);

                    // Softmax
                    softmax_[tid].Run(qkt_buffer, qkt_buffer);

                    // (QK^T)V=O
                    cblas_sgemm(
                        CblasRowMajor, CblasNoTrans, CblasNoTrans,
                        seq_len, dim, seq_len,
                        1.0f, qkt_buffer, seq_len, v_ptr, dim, 0.0f, o_ptr, dim
                    );
                }
            } else if (dtype_ == memory::data_type::bf16) {
                throw std::runtime_error("Attention in bf16 not implemented!");
            }
        }

        // 转置o
        memory o = mm_->get_memory(106, q_md_);
        memory o_view(qvo_divided_md_, dc_->get_engine(), o.get_data_handle());
        reorder_o_attn_.execute(stream, o_attn, o_view);
        // Step #6: get_output
        wo_->forward(o, output, stream);
        stream.wait();
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}