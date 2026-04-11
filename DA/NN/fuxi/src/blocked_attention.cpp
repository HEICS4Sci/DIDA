// #include <dnnl.hpp>
// #include <cmath>
// #include <iostream>

// using namespace dnnl;

// // 假设 S 为总序列长度, D 为头维度, C 为分块大小 (Chunk Size)
// void blocked_scaled_dot_product_attention(
//     engine& eng, stream& strm,
//     float* q_ptr, float* k_ptr, float* v_ptr, float* mask_ptr, float* out_ptr,
//     int64_t S, int64_t D, int64_t C) 
// {
//     // -------------------------------------------------------------
//     // 0. 预计算缩放因子并原地缩放 Q (Q' = Q / sqrt(D))
//     // 这部分可以写一个简单的 OpenMP 循环，比放在 MatMul 里更高效
//     // -------------------------------------------------------------
//     float scale = 1.0f / std::sqrt((float)D);
//     #pragma omp parallel for simd
//     for (int64_t i = 0; i < S * D; ++i) {
//         q_ptr[i] *= scale;
//     }

//     // -------------------------------------------------------------
//     // 1. 创建共享的 K 和 V 的内存对象 (K 需要转置，所以用 strides)
//     // -------------------------------------------------------------
//     // K 原始是 [S, D]，计算 Q*K^T 需要 [D, S]。在 oneDNN 中通过步长实现零拷贝转置
//     memory::dims k_dims = {D, S};
//     memory::dims k_strides = {1, D}; // 注意这里的步长：[列间距, 行间距]
//     auto k_md = memory::desc(k_dims, memory::data_type::f32, k_strides);
//     auto k_mem = memory(k_md, eng, k_ptr);

//     // V 原始是 [S, D]
//     auto v_md = memory::desc({S, D}, memory::data_type::f32, memory::format_tag::ab);
//     auto v_mem = memory(v_md, eng, v_ptr);

//     // -------------------------------------------------------------
//     // 2. 申请【块级】的临时缓冲区 (极大降低内存峰值)
//     // -------------------------------------------------------------
//     // 临时张量 A (保存 Qi * K^T 的结果) -> [C, S]
//     auto chunk_a_md = memory::desc({C, S}, memory::data_type::f32, memory::format_tag::ab);
//     auto chunk_a_mem = memory(chunk_a_md, eng); 
//     // 这个 chunk_a_mem 只有 C * S * 4 字节。假设 S=6483600, C=512, 仅需 13.2 MB！

//     // -------------------------------------------------------------
//     // 3. 构建 Softmax Primitive (可以复用)
//     // -------------------------------------------------------------
//     auto softmax_pd = softmax_forward::primitive_desc(
//         eng, prop_kind::forward_inference, dnnl::algorithm::softmax_accurate, 
//         chunk_a_md, chunk_a_md, 1 // 1 表示沿着序列维度 (S) 做 Softmax
//     );
//     auto softmax_prim = softmax_forward(softmax_pd);

//     // -------------------------------------------------------------
//     // 4. 开始分块循环计算
//     // -------------------------------------------------------------
//     for (int64_t i = 0; i < S; i += C) {
//         int64_t current_chunk = std::min(C, S - i); // 处理边界情况
        
//         // 动态构建当前块的 memory desc (如果当前块小于 C，需要调整维度)
//         auto q_chunk_md = memory::desc({current_chunk, D}, memory::data_type::f32, memory::format_tag::ab);
//         auto a_chunk_md = memory::desc({current_chunk, S}, memory::data_type::f32, memory::format_tag::ab);
//         auto o_chunk_md = memory::desc({current_chunk, D}, memory::data_type::f32, memory::format_tag::ab);

//         // 利用指针偏移创建当前块的 Memory Object (零拷贝)
//         auto q_chunk_mem = memory(q_chunk_md, eng, q_ptr + i * D);
//         auto out_chunk_mem = memory(o_chunk_md, eng, out_ptr + i * D);
        
//         // 同样切片 Mask (假设 Mask 是 [S, S]，这里取 [current_chunk, S])
//         auto mask_chunk_md = memory::desc({current_chunk, S}, memory::data_type::f32, memory::format_tag::ab);
//         auto mask_chunk_mem = memory(mask_chunk_md, eng, mask_ptr + i * S);

//         // --- Step A: MatMul 1 加上 Mask (Qi * K^T + Mi) ---
//         post_ops po;
//         po.append_binary(algorithm::binary_add, mask_chunk_md);
//         primitive_attr matmul1_attr;
//         matmul1_attr.set_post_ops(po);
        
//         auto matmul1_pd = matmul::primitive_desc(eng, q_chunk_md, k_md, a_chunk_md, matmul1_attr);
//         auto matmul1_prim = matmul(matmul1_pd);
        
//         // chunk_a_mem 这里作为输出
//         matmul1_prim.execute(strm, {
//             {DNNL_ARG_SRC, q_chunk_mem},
//             {DNNL_ARG_WEIGHTS, k_mem},
//             {DNNL_ARG_DST, chunk_a_mem},
//             {DNNL_ARG_ATTR_MULTIPLE_POST_OP(0) | DNNL_ARG_SRC_1, mask_chunk_mem} // 传入 Mask
//         });

//         // --- Step B: Softmax ---
//         // 直接在 chunk_a_mem 上进行原地 (In-place) 计算
//         softmax_prim.execute(strm, {
//             {DNNL_ARG_SRC, chunk_a_mem},
//             {DNNL_ARG_DST, chunk_a_mem}
//         });

//         // --- Step C: MatMul 2 (Pi * V) ---
//         auto matmul2_pd = matmul::primitive_desc(eng, a_chunk_md, v_md, o_chunk_md);
//         auto matmul2_prim = matmul(matmul2_pd);
        
//         // 输出直接写回整体的 out_ptr
//         matmul2_prim.execute(strm, {
//             {DNNL_ARG_SRC, chunk_a_mem}, // 这里已经是 Softmax 的结果了
//             {DNNL_ARG_WEIGHTS, v_mem},
//             {DNNL_ARG_DST, out_chunk_mem}
//         });
        
//         strm.wait(); // 如果是 GPU 或异步流，确保块计算完成
//     }
// }