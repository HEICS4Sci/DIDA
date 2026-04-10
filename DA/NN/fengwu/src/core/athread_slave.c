// 从核端实现 - 必须使用 -mslave 编译
// 注意：在从核代码中直接包含必要的头文件
#ifdef __sw_slave__

// 从核端头文件 - 直接在这里包含，不在 athread_utils.h 中
#include <slave.h>
#include <simd.h>

#include "athread_utils.h"

// 线程本地DMA计数器
__thread_local unsigned int D_COUNT = 0;
__thread_local crts_rply_t dma_rply = 0;

// 线程本地参数缓冲区
__thread_local_fix AthreadParamWrap local_param __attribute__((aligned(64)));

// 归约缓冲区
__thread_local double reduce_buf __attribute__((aligned(64)));

// 外部spawn参数声明
extern __uncached SpawnArgs g_spawn_args[64];

// ===== Spawn Proxy Stub =====
// 这是从核端的主循环，持续监听主核的任务请求

void spawn_proxy_stub(void* arg) {
    int cpe_id = athread_tid;  // 获取CPE ID (0-63)
    
    while (1) {
        // 等待主核设置标志
        while (!g_spawn_args[cpe_id].flag) {
            // 自旋等待
        }
        
        // 获取函数指针和参数
        void (*fnptr)(void*) = g_spawn_args[cpe_id].fnptr;
        void* fnarg = g_spawn_args[cpe_id].arg;
        
        // 执行函数
        if (fnptr) {
            fnptr(fnarg);
        }
        
        // 清除标志表示完成
        g_spawn_args[cpe_id].flag = 0;
    }
}

// ===== 归约操作 =====

void athread_reduce_sum_double(double* result) {
    int cpe_id = athread_tid;
    
    // 第一阶段：8x8归约
    // 每个CPE将结果写入共享缓冲区
    reduce_buf = *result;
    
    // 同步所有CPE
    athread_ssync_array();
    
    // CPE 0执行最终归约
    if (cpe_id == 0) {
        double sum = 0.0;
        for (int i = 0; i < 64; i++) {
            // 注意：这里需要访问其他CPE的reduce_buf
            // 实际实现可能需要使用共享内存
            sum += reduce_buf;
        }
        *result = sum;
    }
    
    // 同步确保归约完成
    athread_ssync_array();
}

void athread_reduce_sum_float(float* result) {
    int cpe_id = athread_tid;
    
    reduce_buf = (double)(*result);
    athread_ssync_array();
    
    if (cpe_id == 0) {
        double sum = 0.0;
        for (int i = 0; i < 64; i++) {
            sum += reduce_buf;
        }
        *result = (float)sum;
    }
    
    athread_ssync_array();
}

// ===== 矩阵乘法从核函数 =====

void athread_matmul_slave(void* arg) {
    D_COUNT = 0;
    dma_rply = 0;    
    int cpe_id = athread_tid;
    
    // DMA获取参数
    AthreadMatmulParam* param = (AthreadMatmulParam*)arg;
    AthreadMatmulParam local_param_mm;
    
    D_COUNT++;
    athread_dma_iget(&local_param_mm, param, sizeof(AthreadMatmulParam), &dma_rply);
    athread_dma_wait_value(&dma_rply, D_COUNT);
    
    // 计算此CPE的工作范围
    int64_t M = local_param_mm.M;
    int64_t N = local_param_mm.N;
    int64_t K = local_param_mm.K;
    int64_t tile_size = local_param_mm.tile_size;
    
    int64_t row_start = cpe_id * tile_size;
    int64_t row_end = (row_start + tile_size < M) ? (row_start + tile_size) : M;
    
    if (row_start >= M) {
        return;  // 此CPE无工作
    }
    
    // 分配本地缓冲区 (LDM - Local Data Memory)
    // 注意：LDM大小有限，需要分块处理
    const int LDM_SIZE = 64 * 1024;  // 64KB LDM
    const int MAX_TILE_K = 256;      // K维度分块大小
    
    float local_A[MAX_TILE_K] __attribute__((aligned(64)));
    float local_B[MAX_TILE_K] __attribute__((aligned(64)));
    
    // 对每一行进行计算
    for (int64_t i = row_start; i < row_end; i++) {
        const float* A_row = local_param_mm.A + i * K;
        float* C_row = local_param_mm.C + i * N;
        
        // 对N维度进行计算
        for (int64_t j = 0; j < N; j++) {
            float sum = 0.0f;
            
            // K维度分块
            for (int64_t k_block = 0; k_block < K; k_block += MAX_TILE_K) {
                int64_t k_size = (k_block + MAX_TILE_K < K) ? MAX_TILE_K : (K - k_block);
                
                // DMA传输A的一部分
                D_COUNT++;
                athread_dma_iget(local_A, A_row + k_block, k_size * sizeof(float), &dma_rply);
                
                // DMA传输B的一列
                // 注意：B是按行存储的，需要stride访问
                for (int64_t k = 0; k < k_size; k++) {
                    D_COUNT++;
                    athread_dma_iget(&local_B[k], 
                                    local_param_mm.B + (k_block + k) * N + j,
                                    sizeof(float), &dma_rply);
                }
                
                athread_dma_wait_value(&dma_rply, D_COUNT);
                
                // 计算点积
                for (int64_t k = 0; k < k_size; k++) {
                    sum += local_A[k] * local_B[k];
                }
            }
            
            // 写回结果
            C_row[j] = sum;
        }
    }
}

// ===== LayerNorm从核函数 =====

void athread_layernorm_slave(void* arg) {
    D_COUNT = 0;
    dma_rply = 0;
    int cpe_id = athread_tid;
    
    // DMA获取参数
    AthreadLayerNormParam* param = (AthreadLayerNormParam*)arg;
    AthreadLayerNormParam local_param_ln;
    
    D_COUNT++;
    athread_dma_iget(&local_param_ln, param, sizeof(AthreadLayerNormParam), &dma_rply);
    athread_dma_wait_value(&dma_rply, D_COUNT);
    
    // 计算此CPE的工作范围（按batch分块）
    int64_t batch_size = local_param_ln.batch_size;
    int64_t feature_dim = local_param_ln.feature_dim;
    int64_t tile_size = (batch_size + 64) / 65;
    
    int64_t batch_start = cpe_id * tile_size;
    int64_t batch_end = (batch_start + tile_size < batch_size) ? 
                        (batch_start + tile_size) : batch_size;
    
    if (batch_start >= batch_size) {
        return;
    }
    
    // 分配本地缓冲区
    const int MAX_FEATURE_DIM = 1024;
    float local_input[MAX_FEATURE_DIM] __attribute__((aligned(64)));
    float local_output[MAX_FEATURE_DIM] __attribute__((aligned(64)));
    float local_gamma[MAX_FEATURE_DIM] __attribute__((aligned(64)));
    float local_beta[MAX_FEATURE_DIM] __attribute__((aligned(64)));
    
    // DMA传输gamma和beta（所有batch共享）
    if (feature_dim <= MAX_FEATURE_DIM) {
        D_COUNT++;
        athread_dma_iget(local_gamma, local_param_ln.gamma, 
                        feature_dim * sizeof(float), &dma_rply);
        D_COUNT++;
        athread_dma_iget(local_beta, local_param_ln.beta, 
                        feature_dim * sizeof(float), &dma_rply);
        athread_dma_wait_value(&dma_rply, D_COUNT);
    }
    
    // 处理每个batch
    for (int64_t b = batch_start; b < batch_end; b++) {
        const float* input_ptr = local_param_ln.input + b * feature_dim;
        float* output_ptr = local_param_ln.output + b * feature_dim;
        
        // DMA传输输入
        if (feature_dim <= MAX_FEATURE_DIM) {
            D_COUNT++;
            athread_dma_iget(local_input, input_ptr, 
                            feature_dim * sizeof(float), &dma_rply);
            athread_dma_wait_value(&dma_rply, D_COUNT);
        }
        
        // 计算均值
        float mean = 0.0f;
        for (int64_t i = 0; i < feature_dim; i++) {
            mean += local_input[i];
        }
        mean /= feature_dim;
        
        // 计算方差
        float variance = 0.0f;
        for (int64_t i = 0; i < feature_dim; i++) {
            float diff = local_input[i] - mean;
            variance += diff * diff;
        }
        variance /= feature_dim;
        
        // 归一化
        float inv_std = 1.0f / sqrtf(variance + local_param_ln.epsilon);
        for (int64_t i = 0; i < feature_dim; i++) {
            local_output[i] = (local_input[i] - mean) * inv_std * 
                             local_gamma[i] + local_beta[i];
        }
        
        // DMA写回输出
        if (feature_dim <= MAX_FEATURE_DIM) {
            D_COUNT++;
            athread_dma_iput(output_ptr, local_output, 
                            feature_dim * sizeof(float), &dma_rply);
            athread_dma_wait_value(&dma_rply, D_COUNT);
        }
    }
}

#endif // __sw_slave__
