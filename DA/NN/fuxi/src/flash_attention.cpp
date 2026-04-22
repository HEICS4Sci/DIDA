#include "models.h"
#include <omp.h>
#include <cstring>

static inline __bf16 to_bf16_scalar(float x) {
    return f32_to_bf16_fast(x);
}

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

static inline void apply_mask_fp32_to_fp32(
    float* __restrict__ dst,
    const float* __restrict__ mask,
    size_t count,
    int dim) {
    const float scale = 1.0f / std::sqrt(static_cast<float>(dim));
    if (mask == nullptr) {
        #pragma omp simd
        for (size_t i = 0; i < count; ++i) dst[i] *= scale;
    } else {
        #pragma omp simd
        for (size_t i = 0; i < count; ++i) dst[i] = dst[i] * scale + mask[i];
    }
}

// 你要求的路径：dst 为 bf16，mask 为 fp32
static inline void apply_mask_fp32_to_bf16(
    __bf16* __restrict__ dst,
    const float* __restrict__ mask,
    size_t count,
    int dim) {
    const float scale = 1.0f / std::sqrt(static_cast<float>(dim));
    if (mask == nullptr) {
        #pragma omp simd
        for (size_t i = 0; i < count; ++i) {
            dst[i] = f32_to_bf16_fast(bf16_to_f32_fast(dst[i]) * scale);
        }
    } else {
        #pragma omp simd
        for (size_t i = 0; i < count; ++i) {
            dst[i] = f32_to_bf16_fast(bf16_to_f32_fast(dst[i]) * scale + mask[i]);
        }
    }
}

static inline void apply_mask_fp32_to_bf16_with_factor(
    __bf16* __restrict__ dst,
    const float* __restrict__ mask,
    size_t count,
    int dim,
    float pre_factor) {
    const float scale = 1.0f / std::sqrt(static_cast<float>(dim));
    if (mask == nullptr) {
        #pragma omp simd
        for (size_t i = 0; i < count; ++i) {
            dst[i] = f32_to_bf16_fast(bf16_to_f32_fast(dst[i]) * pre_factor * scale);
        }
    } else {
        #pragma omp simd
        for (size_t i = 0; i < count; ++i) {
            dst[i] = f32_to_bf16_fast(bf16_to_f32_fast(dst[i]) * pre_factor * scale + mask[i]);
        }
    }
}

#include <algorithm>

/**
 * @param src: 输入 K, 形状 [W, S, H, D], 布局为行主序
 * @param dst: 输出 Tiled K, 布局为 [W, H, Packed_Blocks]
 * @param W, S, H, D: 维度大小
 * @param B: ATTENTION_BLK_SIZE
 */
template <typename T>
void pack_k_tiled_fast(const T* __restrict__ src, T* __restrict__ dst, 
                       int W, int S, int H, int D, int B) {
    const int n_blks = (S + B - 1) / B;
    const size_t head_size_src = (size_t)S * H * D;
    const size_t head_size_dst = (size_t)S * D;

    #pragma omp parallel for collapse(2)
    for (int w = 0; w < W; ++w) {
        for (int h = 0; h < H; ++h) {
            // 定位当前 (window, head) 的输入起始位置
            const T* src_ptr_base = src + (size_t)w * head_size_src + h * D;
            // 定位当前 (window, head) 的输出起始位置
            T* dst_ptr = dst + ((size_t)w * H + h) * head_size_dst;

            for (int ib = 0; ib < n_blks; ++ib) {
                int s_start = ib * B;
                int cur_B = std::min(B, S - s_start);

                // 核心转换：将 [cur_B, D] 转置并重排为 [D, cur_B] 的连续块
                // 输入在 src 中的步长是 H * D (跳过其他 heads)
                // 输出在 dst 中是连续的 cur_B * D 空间
                for (int d = 0; d < D; ++d) {
                    for (int b = 0; b < cur_B; ++b) {
                        // 输入索引: (s_start + b) 对应的行，d 对应的列
                        // src_ptr_base 已经偏置到了当前的 head 和 d
                        // 所以只需要偏移 (s_start + b) * (H * D) + d
                        dst_ptr[d * cur_B + b] = src_ptr_base[(size_t)(s_start + b) * H * D + d];
                    }
                }
                // 指向下一个块的起点
                dst_ptr += (size_t)D * cur_B;
            }
        }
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

        // 作为转置的buffer
        mm_->notice(100, qvo_attn_md_);
        mm_->notice(101, kv_md_);
        mm_->notice(102, qvo_attn_md_);
        mm_->notice(103, qvo_attn_md_);

        int max_threads = omp_get_max_threads();
        // qkt buffer，每个线程一份
        qkt_md_ = memory::desc({max_threads, ATTENTION_BLK_SIZE, ATTENTION_BLK_SIZE}, dtype_, memory::format_tag::abc);
        mm_->notice(104, qkt_md_);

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
        #ifdef FUXI_PERFTEST
        auto start1 = std::chrono::high_resolution_clock::now();
        #endif
        wq_->forward(input, q, stream);
        wk_->forward(input, k, stream);
        wv_->forward(input, v, stream);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(q, name_ + ".q_after_linear");
        print_mean_std(k, name_ + ".k_after_linear");
        print_mean_std(v, name_ + ".v_after_linear");
        #endif
        #ifdef FUXI_PERFTEST
        auto end1 = std::chrono::high_resolution_clock::now();
        record_time("Acquire QKV", std::chrono::duration_cast<std::chrono::milliseconds>(end1 - start1).count());
        #endif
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
        #ifdef FUXI_STD_DEBUG
        print_mean_std(q_f32, name_ + ".q_after_rope_fp32");
        print_mean_std(k_f32, name_ + ".k_after_rope_fp32");
        #endif

        // Step #4 reorder back to dtype
        if (dtype_ == memory::data_type::bf16) {
            reorder_q2_.execute(stream, q_f32, q);
            reorder_k2_.execute(stream, k_f32, k);
        }
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(q, name_ + ".q_after_rope_cast");
        print_mean_std(k, name_ + ".k_after_rope_cast");
        #endif

        // qkv转置到128x24x...
        memory q_view(qvo_divided_md_, dc_->get_engine(), q.get_data_handle());
        memory v_view(qvo_divided_md_, dc_->get_engine(), v.get_data_handle());
        memory q_attn = mm_->get_memory(100, qvo_attn_md_);
        memory k_attn = mm_->get_memory(101, kv_md_);
        memory v_attn = mm_->get_memory(102, qvo_attn_md_);
        memory o_attn = mm_->get_memory(103, qvo_attn_md_);

        reorder_qv_attn_.execute(stream, q_view, q_attn);

        reorder_qv_attn_.execute(stream, v_view, v_attn);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(q_attn, name_ + ".q_attn");
        print_mean_std(v_attn, name_ + ".v_attn");
        #endif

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

        if (dtype_ == memory::data_type::f32) {
            pack_k_tiled_fast<float>(reinterpret_cast<const float*>(k.get_data_handle()), reinterpret_cast<float*>(k_base), dims[0], seq_len, dims[1], dim, ATTENTION_BLK_SIZE);
        } else {
            pack_k_tiled_fast<__bf16>(reinterpret_cast<const __bf16*>(k.get_data_handle()), reinterpret_cast<__bf16*>(k_base), dims[0], seq_len, dims[1], dim, ATTENTION_BLK_SIZE);
        }

        void *mask_ptr = mask == nullptr ? nullptr : mask->get_data_handle();

        size_t qkt_stride = qkt_md_.get_strides()[0];
        
        #ifdef FUXI_PERFTEST
        auto start = std::chrono::high_resolution_clock::now();
        #endif
        #pragma omp parallel
        {
            int nthreads = omp_get_num_threads();
            int tid = omp_get_thread_num();

            int tasks_per_thread = (tasks + nthreads - 1) / nthreads;
            int task_start = tid * tasks_per_thread;
            int task_end = std::min((tid + 1) * tasks_per_thread, (int)tasks);

            // 假设宏定义已存在，例如 16 或 32
            const int B = ATTENTION_BLK_SIZE; 
            const int n_blks = (seq_len + B - 1) / B;

            if (dtype_ == memory::data_type::f32) {
                // --- 线程私有的 L1 缓存工作区 ---
                // 相比于之前 seq_len * seq_len (1.5MB)，现在只需要几 KB，完美锁在 L1
                alignas(64) float s_ij_buf[B * B];  // QK^T 的局部结果
                alignas(64) float o_i_buf[B * dim]; // 局部输出 O_i
                alignas(64) float m_i[B];           // 在线 Softmax 的局部最大值
                alignas(64) float l_i[B];           // 在线 Softmax 的局部累加和

                for (int t = task_start; t < task_end; t++) {
                    int w_idx = t / dims[1]; // dims[1] 通常是 num_heads

                    // 获取当前 Task (Window, Head) 的基地址
                    const float *q_task = reinterpret_cast<const float *>(q_base + size * qkvo_task_stride * t);
                    const float *v_task = reinterpret_cast<const float *>(v_base + size * qkvo_task_stride * t);
                    float *o_task       = reinterpret_cast<float *>(o_base + size * qkvo_task_stride * t);
                    
                    // K 已经预先 packed，按照 [W, H, Packed_Blocks] 存储
                    const float *k_task = reinterpret_cast<const float *>(k_base + size * qkvo_task_stride * t);
                    
                    // Mask 是跨 Head 共享的，尺寸为 [W, seq_len * seq_len]
                    const float *mask_task = mask_ptr == nullptr ? nullptr : reinterpret_cast<const float*>(mask_ptr) + w_idx * seq_len * seq_len;

                    // 纯顺序访问的 Mask 运行指针
                    const float *m_blk_ptr = mask_task;

                    // --- 外循环：遍历 Q 的行块 ---
                    for (int ib = 0; ib < n_blks; ib++) {
                        int q_start = ib * B;
                        int cur_Br = std::min(B, (int)seq_len - q_start);
                        
                        const float* q_blk = q_task + q_start * dim;

                        // 初始化当前 Q 块的统计量和输出缓存
                        for (int r = 0; r < cur_Br; ++r) {
                            m_i[r] = -1e20f; 
                            l_i[r] = 0.0f;
                            #pragma omp simd
                            for (int d = 0; d < dim; ++d) {
                                o_i_buf[r * dim + d] = 0.0f;
                            }
                        }

                        // 纯顺序访问的 K 运行指针
                        const float *k_blk_ptr = k_task;

                        // --- 内循环：遍历 K, V 的列块 ---
                        for (int jb = 0; jb < n_blks; jb++) {
                            int kv_start = jb * B;
                            int cur_Bc = std::min(B, (int)seq_len - kv_start);
                            
                            const float* v_blk = v_task + kv_start * dim;

                            // 1. 计算 S_ij = Q_i * K_j^T
                            // q_blk: [cur_Br, dim], k_blk_ptr: [dim, cur_Bc] (物理内存已转置为连续块)
                            cblas_sgemm(
                                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                                cur_Br, cur_Bc, dim,
                                1.0f, q_blk, dim, 
                                k_blk_ptr, cur_Bc, 
                                0.0f, s_ij_buf, cur_Bc
                            );

                            // 步进 K 指针到下一个块
                            k_blk_ptr += dim * cur_Bc;

                            // 2. 缩放与 Mask 融合
                            // m_blk_ptr 已指向对应的块，因为我们在 ib 和 jb 循环中是严格顺序推进的
                            apply_mask_fp32_to_fp32(s_ij_buf, m_blk_ptr, (size_t)cur_Br * cur_Bc, dim);
                            if (m_blk_ptr)
                                m_blk_ptr += cur_Br * cur_Bc; // 步进 Mask 指针

                            // 3. 在线 Softmax 与 O_i 更新
                            for (int r = 0; r < cur_Br; ++r) {
                                float m_old = m_i[r];
                                float m_block = -1e20f;
                                float* s_row = s_ij_buf + r * cur_Bc;
                                
                                // a) 寻找局部最大值
                                #pragma omp simd reduction(max:m_block)
                                for (int c = 0; c < cur_Bc; ++c) {
                                    m_block = std::max(m_block, s_row[c]);
                                }
                                
                                float m_new = std::max(m_old, m_block);
                                float alpha = std::exp(m_old - m_new);
                                
                                // b) 计算 exp(S) 并累加局部和
                                float l_block = 0.0f;
                                #pragma omp simd reduction(+:l_block)
                                for (int c = 0; c < cur_Bc; ++c) {
                                    s_row[c] = std::exp(s_row[c] - m_new);
                                    l_block += s_row[c];
                                }
                                
                                // c) 使用缩放因子修正历史 O_i
                                float* o_row = o_i_buf + r * dim;
                                #pragma omp simd
                                for (int d = 0; d < dim; ++d) {
                                    o_row[d] *= alpha;
                                }
                                
                                // d) 更新统计量
                                l_i[r] = l_i[r] * alpha + l_block;
                                m_i[r] = m_new;
                            }

                            // 4. 计算并累加 (S_exp) * V_j 到 O_i
                            // s_ij_buf: [cur_Br, cur_Bc], v_blk: [cur_Bc, dim]
                            // 注意：beta=1.0f，表示将结果累加到已修正的 o_i_buf 中
                            cblas_sgemm(
                                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                                cur_Br, dim, cur_Bc,
                                1.0f, s_ij_buf, cur_Bc,
                                v_blk, dim,
                                1.0f, o_i_buf, dim
                            );
                        }

                        // --- 结算当前 Q 块的最终输出 ---
                        // O_i = O_i / L_i，并写回显存/主存
                        float* o_out_blk = o_task + q_start * dim;
                        for (int r = 0; r < cur_Br; ++r) {
                            float inv_l = 1.0f / l_i[r];
                            float* o_row = o_i_buf + r * dim;
                            float* o_out_row = o_out_blk + r * dim;
                            
                            #pragma omp simd
                            for (int d = 0; d < dim; ++d) {
                                o_out_row[d] = o_row[d] * inv_l;
                            }
                        }
                    }
                }
            } else if (dtype_ == memory::data_type::bf16) {
                alignas(64) __bf16 s_ij_buf[B * B];
                alignas(64) __bf16 o_i_buf[B * dim];
                alignas(64) float m_i[B];
                alignas(64) float l_i[B];
                const __bf16 alpha = vcvth_bf16_f32(1.0f);
                const __bf16 beta0 = vcvth_bf16_f32(0.0f);
                for (int t = task_start; t < task_end; t++) {
                    int w_idx = t / dims[1];
                    const __bf16 *q_task = reinterpret_cast<const __bf16 *>(q_base + size * qkvo_task_stride * t);
                    const __bf16 *v_task = reinterpret_cast<const __bf16 *>(v_base + size * qkvo_task_stride * t);
                    __bf16 *o_task = reinterpret_cast<__bf16 *>(o_base + size * qkvo_task_stride * t);
                    const __bf16 *k_task = reinterpret_cast<const __bf16 *>(k_base + size * qkvo_task_stride * t);
                    const float *mask_task = mask_ptr == nullptr ? nullptr : reinterpret_cast<const float*>(mask_ptr) + w_idx * seq_len * seq_len;
                    const float *m_blk_ptr = mask_task;

                    for (int ib = 0; ib < n_blks; ib++) {
                        int q_start = ib * B;
                        int cur_Br = std::min(B, (int)seq_len - q_start);
                        const __bf16* q_blk = q_task + q_start * dim;

                        for (int r = 0; r < cur_Br; ++r) {
                            m_i[r] = -1e20f;
                            l_i[r] = 0.0f;
                            for (int d = 0; d < dim; ++d) o_i_buf[r * dim + d] = f32_to_bf16_fast(0.0f);
                        }

                        const __bf16 *k_blk_ptr = k_task;
                        for (int jb = 0; jb < n_blks; jb++) {
                            int kv_start = jb * B;
                            int cur_Bc = std::min(B, (int)seq_len - kv_start);
                            const __bf16* v_blk = v_task + kv_start * dim;

                            // qkt 结果保持 bf16
                            cblas_bgemm(
                                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                                cur_Br, cur_Bc, dim,
                                alpha, reinterpret_cast<const __bf16 *>(q_blk), dim,
                                reinterpret_cast<const __bf16 *>(k_blk_ptr), cur_Bc,
                                beta0, reinterpret_cast<__bf16 *>(s_ij_buf), cur_Bc
                            );
                            k_blk_ptr += dim * cur_Bc;

                            // 仅 mask 是 fp32，直接融合到 bf16 qkt
                            apply_mask_fp32_to_bf16(s_ij_buf, m_blk_ptr, (size_t)cur_Br * cur_Bc, dim);
                            if (m_blk_ptr) m_blk_ptr += cur_Br * cur_Bc;

                            // online softmax: 统计在 fp32，qkt/o 累积缓冲保持 bf16 存储
                            for (int r = 0; r < cur_Br; ++r) {
                                float m_old = m_i[r];
                                float m_block = -1e20f;
                                __bf16* s_row = s_ij_buf + r * cur_Bc;
                                for (int c = 0; c < cur_Bc; ++c) {
                                    m_block = std::max(m_block, bf16_to_f32_fast(s_row[c]));
                                }
                                float m_new = std::max(m_old, m_block);
                                float alpha_row = std::exp(m_old - m_new);
                                float l_block = 0.0f;
                                for (int c = 0; c < cur_Bc; ++c) {
                                    float p = std::exp(bf16_to_f32_fast(s_row[c]) - m_new);
                                    s_row[c] = f32_to_bf16_fast(p);
                                    l_block += p;
                                }
                                __bf16* o_row = o_i_buf + r * dim;
                                for (int d = 0; d < dim; ++d) {
                                    o_row[d] = f32_to_bf16_fast(bf16_to_f32_fast(o_row[d]) * alpha_row);
                                }
                                l_i[r] = l_i[r] * alpha_row + l_block;
                                m_i[r] = m_new;
                            }

                            cblas_bgemm(
                                CblasRowMajor, CblasNoTrans, CblasNoTrans,
                                cur_Br, dim, cur_Bc,
                                alpha, reinterpret_cast<const __bf16 *>(s_ij_buf), cur_Bc,
                                reinterpret_cast<const __bf16 *>(v_blk), dim,
                                alpha, reinterpret_cast<__bf16 *>(o_i_buf), dim
                            );
                        }

                        __bf16* o_out_blk = o_task + q_start * dim;
                        for (int r = 0; r < cur_Br; ++r) {
                            float inv_l = 1.0f / l_i[r];
                            __bf16* o_row = o_i_buf + r * dim;
                            __bf16* o_out_row = o_out_blk + r * dim;
                            for (int d = 0; d < dim; ++d) {
                                o_out_row[d] = f32_to_bf16_fast(bf16_to_f32_fast(o_row[d]) * inv_l);
                            }
                        }
                    }
                }
            }
        }
        #ifdef FUXI_PERFTEST
        auto end = std::chrono::high_resolution_clock::now();
        record_time("Attention Core", std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count());
        #endif
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(o_attn, name_ + ".o_attn_after_core");
        #endif

        // 转置o
        memory o = mm_->get_memory(106, q_md_);
        memory o_view(qvo_divided_md_, dc_->get_engine(), o.get_data_handle());
        reorder_o_attn_.execute(stream, o_attn, o_view);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(o, name_ + ".o_after_reorder");
        #endif
        // Step #6: get_output
        wo_->forward(o, output, stream);
        #ifdef FUXI_STD_DEBUG
        stream.wait();
        print_mean_std(output, name_ + ".after_wo");
        #endif
        stream.wait();
        #ifdef FUXI_VERBOSE
        std::cout << "Finished forwarding module " << name_ << std::endl;
        #endif
    } catch (const std::exception& e) {
        std::cerr << "Error occurred when forwarding module " << name_ << " : " << e.what() << std::endl;
    }
}