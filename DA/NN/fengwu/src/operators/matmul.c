#include "operators.h"
#include "timing.h"
#include "arch_config.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "fengwu_log.h"
extern void sw_RowMajor_sgemm(
                const int transa, const int transb,
                const int m, const int n, const int k,
                const float alpha,
                const float* a, const int lda,
                const float* b, const int ldb,
                const float beta,
                float* c, const int ldc);
#if defined(USE_ONEDNN)
// ===================== 920F平台：oneDNN实现 =====================
#include <omp.h>
#include <dnnl.h>

// 全局oneDNN引擎和流
static dnnl_engine_t g_engine = NULL;
static dnnl_stream_t g_stream = NULL;
static int g_onednn_initialized = 0;

// 初始化oneDNN引擎和流
static int init_onednn() {
    if (g_onednn_initialized) {
        return 0;
    }
    
    dnnl_status_t status = dnnl_engine_create(&g_engine, dnnl_cpu, 0);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create oneDNN engine: %d\n", status);
        return -1;
    }
    
    status = dnnl_stream_create(&g_stream, g_engine, dnnl_stream_default_flags);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create oneDNN stream: %d\n", status);
        dnnl_engine_destroy(g_engine);
        g_engine = NULL;
        return -1;
    }
    
    g_onednn_initialized = 1;
    return 0;
}

/* 主线程预热：在主线程中创建 engine/stream，避免在 OpenMP 工作线程中首次创建触发 DPC++ 设备查询 */
void op_onednn_warmup_matmul(void) {
    (void)init_onednn();
}

// 清理oneDNN资源
void cleanup_onednn() {
    if (g_stream != NULL) {
        dnnl_stream_destroy(g_stream);
        g_stream = NULL;
    }
    if (g_engine != NULL) {
        dnnl_engine_destroy(g_engine);
        g_engine = NULL;
    }
    g_onednn_initialized = 0;
}

// 使用oneDNN实现的矩阵乘法核心
void op_matmul_sme_kernel(const float* A, const float* B, float* C,
                          int64_t M, int64_t N, int64_t K) {
    if (init_onednn() != 0) {
        fengwu_eprintf( "ERROR: Failed to initialize oneDNN\n");
        return;
    }
    
    dnnl_status_t status;
    
    // 创建内存描述符 - oneDNN 3.x使用堆上分配的指针
    // A: [M, K], B: [K, N], C: [M, N]
    dnnl_memory_desc_t a_md = NULL;
    dnnl_memory_desc_t b_md = NULL;
    dnnl_memory_desc_t c_md = NULL;
    
    dnnl_dims_t a_dims = {M, K};
    dnnl_dims_t b_dims = {K, N};
    dnnl_dims_t c_dims = {M, N};
    
    // 使用dnnl_memory_desc_create_with_tag创建memory descriptor
    // 这是oneDNN 3.x的正确API（堆上分配）
    // 对于matmul，如果输入数据已经是plain format（行优先），直接使用plain format
    // 这样可以避免格式不匹配导致的NaN问题
    // A: [M, K] - 行优先格式 dnnl_ab
    status = dnnl_memory_desc_create_with_tag(&a_md, 2, a_dims, dnnl_f32, dnnl_ab);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create A memory descriptor: %d\n", status);
        return;
    }
    
    // B: [K, N] - 行优先格式 dnnl_ab
    status = dnnl_memory_desc_create_with_tag(&b_md, 2, b_dims, dnnl_f32, dnnl_ab);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create B memory descriptor: %d\n", status);
        dnnl_memory_desc_destroy(a_md);
        return;
    }
    
    // C: [M, N] - 行优先格式 dnnl_ab（plain format，n轴连续）
    status = dnnl_memory_desc_create_with_tag(&c_md, 2, c_dims, dnnl_f32, dnnl_ab);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create C memory descriptor: %d\n", status);
        dnnl_memory_desc_destroy(b_md);
        dnnl_memory_desc_destroy(a_md);
        return;
    }
    
    // 创建matmul原始描述符
    // oneDNN 3.x: dnnl_memory_desc_t 是指针类型，直接传递指针
    dnnl_primitive_desc_t matmul_pd;
    status = dnnl_matmul_primitive_desc_create(
        &matmul_pd,
        g_engine,
        a_md,       // oneDNN 3.x: 直接传递指针
        b_md,       // oneDNN 3.x: 直接传递指针
        NULL,       // 无bias
        c_md,       // oneDNN 3.x: 直接传递指针
        NULL        // 无属性
    );
    
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create matmul primitive descriptor: %d\n", status);
        fengwu_eprintf( "  This usually means invalid arguments. Checking parameters:\n");
        fengwu_eprintf( "  - A dimensions: M=%ld, K=%ld\n", M, K);
        fengwu_eprintf( "  - B dimensions: K=%ld, N=%ld\n", K, N);
        fengwu_eprintf( "  - C dimensions: M=%ld, N=%ld\n", M, N);
        fengwu_eprintf( "  - K dimension match? A[1]=%ld should equal B[0]=%ld\n", K, K);
        fflush(stderr);
        // oneDNN 3.x: 清理堆上分配的memory descriptors
        dnnl_memory_desc_destroy(c_md);
        dnnl_memory_desc_destroy(b_md);
        dnnl_memory_desc_destroy(a_md);
        return;
    }
    
    // 创建matmul原始对象
    dnnl_primitive_t matmul_prim;
    status = dnnl_primitive_create(&matmul_prim, matmul_pd);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create matmul primitive: %d\n", status);
        dnnl_primitive_desc_destroy(matmul_pd);
        // oneDNN 3.x: 清理堆上分配的memory descriptors
        dnnl_memory_desc_destroy(c_md);
        dnnl_memory_desc_destroy(b_md);
        dnnl_memory_desc_destroy(a_md);
        return;
    }
    
    // 从primitive descriptor查询实际使用的memory descriptors
    const_dnnl_memory_desc_t matmul_src_md = NULL;
    const_dnnl_memory_desc_t matmul_weights_md = NULL;
    const_dnnl_memory_desc_t matmul_dst_md = NULL;
    
    status = dnnl_primitive_desc_query(matmul_pd, dnnl_query_src_md, 0, &matmul_src_md);
    if (status != dnnl_success || !matmul_src_md) {
        fengwu_eprintf( "ERROR: Failed to query src memory desc from primitive desc: %d\n", status);
        dnnl_primitive_destroy(matmul_prim);
        dnnl_primitive_desc_destroy(matmul_pd);
        dnnl_memory_desc_destroy(c_md);
        dnnl_memory_desc_destroy(b_md);
        dnnl_memory_desc_destroy(a_md);
        return;
    }
    
    status = dnnl_primitive_desc_query(matmul_pd, dnnl_query_weights_md, 0, &matmul_weights_md);
    if (status != dnnl_success || !matmul_weights_md) {
        fengwu_eprintf( "ERROR: Failed to query weights memory desc from primitive desc: %d\n", status);
        dnnl_primitive_destroy(matmul_prim);
        dnnl_primitive_desc_destroy(matmul_pd);
        dnnl_memory_desc_destroy(c_md);
        dnnl_memory_desc_destroy(b_md);
        dnnl_memory_desc_destroy(a_md);
        return;
    }
    
    status = dnnl_primitive_desc_query(matmul_pd, dnnl_query_dst_md, 0, &matmul_dst_md);
    if (status != dnnl_success || !matmul_dst_md) {
        fengwu_eprintf( "ERROR: Failed to query dst memory desc from primitive desc: %d\n", status);
        dnnl_primitive_destroy(matmul_prim);
        dnnl_primitive_desc_destroy(matmul_pd);
        dnnl_memory_desc_destroy(c_md);
        dnnl_memory_desc_destroy(b_md);
        dnnl_memory_desc_destroy(a_md);
        return;
    }
    
    // 创建内存对象
    // 重要：使用原始的内存描述符（a_md, b_md, c_md）创建内存对象
    // 因为我们的数据已经是plain format（dnnl_ab），而primitive descriptor也是用plain format创建的
    // 使用查询到的格式可能导致格式不匹配，从而产生NaN
    // oneDNN的matmul支持plain format输入，所以直接使用原始描述符是安全的
    dnnl_memory_t a_mem, b_mem, c_mem;
    
    status = dnnl_memory_create(&a_mem, a_md, g_engine, (void*)A);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create A memory: %d\n", status);
        goto cleanup;
    }
    
    status = dnnl_memory_create(&b_mem, b_md, g_engine, (void*)B);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create B memory: %d\n", status);
        dnnl_memory_destroy(a_mem);
        goto cleanup;
    }
    
    status = dnnl_memory_create(&c_mem, c_md, g_engine, (void*)C);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create C memory: %d\n", status);
        dnnl_memory_destroy(a_mem);
        dnnl_memory_destroy(b_mem);
        goto cleanup;
    }
    
    // 执行matmul
    dnnl_exec_arg_t args[] = {
        {DNNL_ARG_SRC, a_mem},
        {DNNL_ARG_WEIGHTS, b_mem},
        {DNNL_ARG_DST, c_mem},
    };
    
    int nargs = 3;
    
    status = dnnl_primitive_execute(matmul_prim, g_stream, nargs, args);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to execute matmul primitive: %d\n", status);
    }
    
    // 等待执行完成
    dnnl_stream_wait(g_stream);
    
    // 清理内存对象
    dnnl_memory_destroy(a_mem);
    dnnl_memory_destroy(b_mem);
    dnnl_memory_destroy(c_mem);
    
    // 清理原始对象和描述符
    dnnl_primitive_destroy(matmul_prim);
    dnnl_primitive_desc_destroy(matmul_pd);
    // oneDNN 3.x: 清理堆上分配的memory descriptors
    dnnl_memory_desc_destroy(c_md);
    dnnl_memory_desc_destroy(b_md);
    dnnl_memory_desc_destroy(a_md);
    return;
    
cleanup:
    // 清理原始对象和描述符（仅在错误路径）
    dnnl_primitive_destroy(matmul_prim);
    dnnl_primitive_desc_destroy(matmul_pd);
    // oneDNN 3.x: 清理堆上分配的memory descriptors
    dnnl_memory_desc_destroy(c_md);
    dnnl_memory_desc_destroy(b_md);
    dnnl_memory_desc_destroy(a_md);
}

#elif defined(USE_ATHREAD)
// ===================== SW平台：Athread实现 =====================
#include "athread_utils.h"

#ifdef __sw_64__

// 从核函数声明 - 使用 SLAVE_FUN 宏
extern void SLAVE_FUN(athread_matmul_slave)(void* arg);

// Athread加速的矩阵乘法
void op_matmul_athread(const float* A, const float* B, float* C,
                       int64_t M, int64_t N, int64_t K) {
    // 准备参数
    AthreadMatmulParam param;
    param.A = A;
    param.B = B;
    param.C = C;
    param.M = M;
    param.N = N;
    param.K = K;
    param.tile_size = athread_calc_tile_size(M);
    
    // 使用 athread_spawn 启动从核计算（不是 spawn_proxy_run）
    athread_spawn(athread_matmul_slave, &param);
    
    // MPE处理剩余行
    int64_t mpe_start = ATHREAD_NUM_CPES * param.tile_size;
    if (mpe_start < M) {
        for (int64_t i = mpe_start; i < M; i++) {
            const float* A_row = A + i * K;
            float* C_row = C + i * N;
            
            for (int64_t j = 0; j < N; j++) {
                float sum = 0.0f;
                
                // 使用SIMD优化
                #pragma ivdep
                for (int64_t k = 0; k < K; k++) {
                    sum += A_row[k] * B[k * N + j];
                }
                
                C_row[j] = sum;
            }
        }
    }
    
    // 等待从核完成
    athread_join();
}

// 批量矩阵乘法的Athread实现
void op_batch_matmul_athread(const float* A, const float* B, float* C,
                             int64_t batch_size, int64_t M, int64_t N, int64_t K) {
    // 按batch分块给CPE
    int64_t tile_size = athread_calc_tile_size(batch_size);
    
    // 为每个batch准备参数
    for (int64_t batch = 0; batch < batch_size; batch++) {
        const float* A_batch = A + batch * M * K;
        const float* B_batch = B + batch * K * N;
        float* C_batch = C + batch * M * N;
        
        // 如果batch数量足够多，可以并行处理多个batch
        if (batch < ATHREAD_NUM_CPES * tile_size) {
            // 使用Athread加速
            op_matmul_athread(A_batch, B_batch, C_batch, M, N, K);
        } else {
            // MPE处理剩余batch
            // 这里可以调用swblas或其他优化实现
            extern void sw_RowMajor_sgemm(
                const int transa, const int transb,
                const int m, const int n, const int k,
                const float alpha,
                const float* a, const int lda,
                const float* b, const int ldb,
                const float beta,
                float* c, const int ldc);
            
            sw_RowMajor_sgemm(111, 111, M, N, K,
                             1.0f, A_batch, K, B_batch, N,
                             0.0f, C_batch, N);
        }
    }
}

// 使用Athread实现的矩阵乘法核心
void op_matmul_sme_kernel(const float* A, const float* B, float* C,
                          int64_t M, int64_t N, int64_t K) {
    int transA = 111;
    int transB = 111;
    float alpha = 1.0f;
    float beta = 0.0f;

    sw_RowMajor_sgemm(transA, transB, M, N, K,
                  alpha, A, K, B, N,
                  beta, C, N);
}

// 清理函数（保持接口兼容）
void cleanup_onednn() {
    // Athread 不需要清理
}

#else // !__sw_64__

// 非神威平台回退到swblas实现
void op_matmul_sme_kernel(const float* A, const float* B, float* C,
                          int64_t M, int64_t N, int64_t K) {
    extern void sw_RowMajor_sgemm(
        const char transa, const char transb,
        const int m, const int n, const int k,
        const float alpha,
        const float* a, const int lda,
        const float* b, const int ldb,
        const float beta,
        float* c, const int ldc);
    
    sw_RowMajor_sgemm('N', 'N', M, N, K,
                     1.0f, A, K, B, N,
                     0.0f, C, N);
}

// 清理函数（保持接口兼容）
void cleanup_onednn() {
    // swblas 不需要清理
}

#endif // __sw_64__

#elif defined(USE_SWBLAS)
// ===================== SW平台：swblas实现（当USE_ATHREAD未定义时使用） =====================
#include <omp.h>

// swblas SGEMM 函数声明
// 神威 BLAS 使用 sw_RowMajor_sgemm 接口
// C = alpha * op(A) * op(B) + beta * C
extern void sw_RowMajor_sgemm(
    const char transa, const char transb,
    const int m, const int n, const int k,
    const float alpha,
    const float* a, const int lda,
    const float* b, const int ldb,
    const float beta,
    float* c, const int ldc);

// 使用swblas实现的矩阵乘法核心
void op_matmul_sme_kernel(const float* A, const float* B, float* C,
                          int64_t M, int64_t N, int64_t K) {
    // 使用 swblas 的 sw_RowMajor_sgemm 函数
    // C = 1.0 * A * B + 0.0 * C
    // A: [M, K], B: [K, N], C: [M, N]
    
    const char transa = 'N';  // A 不转置
    const char transb = 'N';  // B 不转置
    int m = (int)M;
    int n = (int)N;
    int k = (int)K;
    float alpha = 1.0f;
    float beta = 0.0f;
    int lda = k;  // A 的 leading dimension (行优先)
    int ldb = n;  // B 的 leading dimension (行优先)
    int ldc = n;  // C 的 leading dimension (行优先)
    
    sw_RowMajor_sgemm(transa, transb, m, n, k,
                      alpha, A, lda, B, ldb,
                      beta, C, ldc);
}

// 清理函数（保持接口兼容）
void cleanup_onednn() {
    // swblas 不需要清理
}

#else
#error "No matmul implementation selected. Please define USE_ONEDNN, USE_ATHREAD, or USE_SWBLAS"
#endif

// ===================== 架构无关的实现 =====================
#include <omp.h>

#if defined(ARCH_920F) || defined(ARCH_X86)
// 920F/X86平台：使用 sgemm_ (Fortran接口)，与 window_attention.c 保持一致
#ifndef SGEMM_PARALLEL_THRESHOLD
#define SGEMM_PARALLEL_THRESHOLD 1000000LL
#endif
extern void sgemm_(const char* transa, const char* transb,
                   const int* m, const int* n, const int* k,
                   const float* alpha, const float* a, const int* lda,
                   const float* b, const int* ldb,
                   const float* beta, float* c, const int* ldc);
#endif

void op_matmul(const Tensor* a, const Tensor* b, Tensor* c, OpContext* ctx) {
    TIMING_FUNC_START();
    if (!a || !b || !c) {
        fengwu_eprintf( "ERROR: NULL tensor in op_matmul!\n");
        fengwu_eprintf( "  a=%p, b=%p, c=%p\n", (void*)a, (void*)b, (void*)c);
        fflush(stderr);
        return;
    }
    
    if (!a->data || !b->data || !c->data) {
        fengwu_eprintf( "ERROR: NULL data pointer in op_matmul!\n");
        fengwu_eprintf( "  a->data=%p, b->data=%p, c->data=%p\n",
                a->data, b->data, c->data);
        fflush(stderr);
        return;
    }
    
    int64_t M = a->shape[0];
    int64_t K = a->shape[1];
    int64_t N = b->shape[1];
    
    const float* A = (const float*)a->data;
    const float* B = (const float*)b->data;
    float* C = (float*)c->data;

#if defined(ARCH_920F) || defined(ARCH_X86)
    // 行主序 C[M,N] = A[M,K] * B[K,N]
    // 等价于列主序 sgemm_('N','N', N, M, K, ...)
    int M_i = (int)M, N_i = (int)N, K_i = (int)K;
    float alpha = 1.0f, beta = 0.0f;

    int64_t mnk = M * N * K;
    if (mnk > SGEMM_PARALLEL_THRESHOLD) {
        // 大矩阵：动态获取线程数并行分块
        int max_th = omp_get_max_threads();
        if (max_th <= 0) max_th = 8;
        int num_par_threads = max_th;

        // 高瘦矩阵检测：M 很小但 N 很大时，沿 M 分块会导致每个线程分到的行数太少
        // 改为沿 N（列）维度分块，每个线程计算 C 的一段列
        // 行主序 C[M,N] = A[M,K] * B[K,N]
        // 列主序等价: sgemm_('N','N', N, M, K, alpha, B, N, A, K, beta, C, N)
        // 沿 N 分块: 每个线程计算 C[:,col_start:col_start+my_cols]
        //   = A[M,K] * B[K, col_start:col_start+my_cols]
        // 列主序: sgemm_('N','N', my_cols, M, K, alpha, B+col_start, N, A, K, beta, C+col_start, N)
        if (M_i < 1000 && N_i >= num_par_threads * 4) {
            // 沿 N 维度分块
            #pragma omp parallel num_threads(num_par_threads)
            {
                int tid = omp_get_thread_num();
                int nthreads = omp_get_num_threads();
                int cols_per_thread = N_i / nthreads;
                int remainder = N_i % nthreads;
                int my_start = tid * cols_per_thread + (tid < remainder ? tid : remainder);
                int my_cols = cols_per_thread + (tid < remainder ? 1 : 0);

                if (my_cols > 0) {
                    const float* B_chunk = B + my_start;       // B 列偏移，stride 仍为 N_i
                    float* C_chunk = C + my_start;             // C 列偏移，stride 仍为 N_i
                    char transa = 'N', transb = 'N';
                    sgemm_(&transa, &transb, &my_cols, &M_i, &K_i,
                           &alpha, B_chunk, &N_i,
                           A, &K_i,
                           &beta, C_chunk, &N_i);
                }
            }
        } else {
            // 默认：沿 M（行）维度分块
            #pragma omp parallel num_threads(num_par_threads)
            {
                int tid = omp_get_thread_num();
                int nthreads = omp_get_num_threads();
                int rows_per_thread = M_i / nthreads;
                int remainder = M_i % nthreads;
                int my_start = tid * rows_per_thread + (tid < remainder ? tid : remainder);
                int my_rows = rows_per_thread + (tid < remainder ? 1 : 0);

                if (my_rows > 0) {
                    const float* A_chunk = A + (int64_t)my_start * K_i;
                    float* C_chunk = C + (int64_t)my_start * N_i;
                    char transa = 'N', transb = 'N';
                    sgemm_(&transa, &transb, &N_i, &my_rows, &K_i,
                           &alpha, B, &N_i,
                           A_chunk, &K_i,
                           &beta, C_chunk, &N_i);
                }
            }
        }
    } else {
        // 小矩阵：单线程调用
        char transa = 'N', transb = 'N';
        sgemm_(&transa, &transb, &N_i, &M_i, &K_i,
               &alpha, B, &N_i,
               A, &K_i,
               &beta, C, &N_i);
    }
#else
    // SW平台：走原实现
    op_matmul_sme_kernel(A, B, C, M, N, K);
#endif
    TIMING_FUNC_END();
}

void op_batch_matmul(const Tensor* a, const Tensor* b, Tensor* c, OpContext* ctx) {
    int64_t batch_size = a->shape[0];
    int64_t M = a->shape[1];
    int64_t K = a->shape[2];
    int64_t N = b->shape[2];
    
    const float* A = (const float*)a->data;
    const float* B = (const float*)b->data;
    float* C = (float*)c->data;
    
    #pragma omp parallel for
    for (int64_t batch = 0; batch < batch_size; batch++) {
        const float* A_batch = A + batch * M * K;
        const float* B_batch = B + batch * K * N;
        float* C_batch = C + batch * M * N;
        
        op_matmul_sme_kernel(A_batch, B_batch, C_batch, M, N, K);
    }
}
