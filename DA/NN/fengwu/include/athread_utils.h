#ifndef FENGWU_ATHREAD_UTILS_H
#define FENGWU_ATHREAD_UTILS_H

#include <stdint.h>

#ifdef __sw_64__

#ifdef __sw_host__
// 主核端头文件
#include <athread.h>
#endif

// 注意：不在头文件中包含 simd.h 和 slave.h
// 这些应该在从核 .c 文件中直接包含

#endif // __sw_64__

// Athread 配置常量
#define ATHREAD_NUM_CPES 64
#define ATHREAD_TOTAL_CORES 65  // 64 CPEs + 1 MPE
#define ATHREAD_HASH_TABLE_SIZE 47
#define ATHREAD_KEY_LEN 32

// 参数包装结构 - 用于主从核之间传递参数
typedef struct {
    int64_t range[4][2];      // 计算范围 [start, end) for each dimension
    int64_t tile[4];          // 分块大小
    int64_t total_tiles[4];   // 总分块数
    int32_t hash_value;       // 函数哈希值
    const void* functor;      // 函数指针或数据指针
    double reduce_result;     // 归约结果
    void* extra_data;         // 额外数据指针
} AthreadParamWrap;

// 矩阵乘法专用参数
typedef struct {
    const float* A;
    const float* B;
    float* C;
    int64_t M;
    int64_t N;
    int64_t K;
    int64_t tile_size;
} AthreadMatmulParam;

// LayerNorm专用参数
typedef struct {
    const float* input;
    float* output;
    const float* gamma;
    const float* beta;
    int64_t batch_size;
    int64_t feature_dim;
    float epsilon;
} AthreadLayerNormParam;

// 卷积专用参数
typedef struct {
    const float* input;
    const float* weight;
    const float* bias;
    float* output;
    int64_t batch;
    int64_t in_channels;
    int64_t out_channels;
    int64_t height;
    int64_t width;
    int64_t kernel_h;
    int64_t kernel_w;
    int64_t stride_h;
    int64_t stride_w;
    int64_t pad_h;
    int64_t pad_w;
} AthreadConvParam;

#ifdef __sw_64__

// ===== Spawn Proxy 机制 =====
// 用于快速启动从核线程

typedef struct {
    void (*fnptr)(void*);
    void* arg;
    volatile int flag;
} SpawnArgs;

// 初始化 spawn proxy
void spawn_proxy_init(void);

// 运行从核函数
void spawn_proxy_run(void (*fnptr)(void*), void* arg);

// 等待从核完成
void spawn_proxy_join(void);

// ===== 哈希表机制 =====
// 用于函数注册和查找

typedef struct AthreadHashNode {
    int32_t* key;
    void (*fp)(AthreadParamWrap*, int32_t);
    struct AthreadHashNode* next;
} AthreadHashNode;

// 初始化哈希表
void athread_hash_table_init(void);

// 插入函数到哈希表
int athread_hash_table_insert(AthreadHashNode* node);

// 查找函数
AthreadHashNode* athread_hash_table_lookup(int32_t hash_value);

// 计算哈希值
uint32_t athread_hash(const int32_t* key);

// ===== 工具函数 =====

// 计算分块大小
static inline int64_t athread_calc_tile_size(int64_t total_size) {
    return (total_size + ATHREAD_TOTAL_CORES - 1) / ATHREAD_TOTAL_CORES;
}

// 计算CPE的工作范围
static inline void athread_calc_cpe_range(int64_t total_size, int64_t tile_size,
                                          int32_t cpe_id, int64_t* start, int64_t* end) {
    *start = cpe_id * tile_size;
    *end = (*start + tile_size < total_size) ? (*start + tile_size) : total_size;
}

// 计算MPE的工作范围
static inline void athread_calc_mpe_range(int64_t total_size, int64_t tile_size,
                                          int64_t* start, int64_t* end) {
    *start = ATHREAD_NUM_CPES * tile_size;
    *end = total_size;
}

// ===== 从核端工具 =====

#ifdef __sw_slave__

// 线程本地DMA计数器 —— 实际上每个从核有自己的全局变量
extern __thread_local crts_rply_t dma_rply;
extern __thread_local unsigned int D_COUNT;

// DMA传输宏
#define ATHREAD_DMA_GET(local, remote, size) \
    do { \
        D_COUNT++; \
        athread_dma_iget(local, remote, size, &dma_rply); \
    } while(0)

#define ATHREAD_DMA_WAIT() \
    do { \
        athread_dma_wait_value(&dma_rply, D_COUNT); \
    } while(0)

// 归约操作
void athread_reduce_sum_double(double* result);
void athread_reduce_sum_float(float* result);

#endif // __sw_slave__
#endif // __sw_64__

// ===== 通用接口 (兼容非神威平台) =====

// 初始化Athread系统
void athread_system_init(void);

// 清理Athread系统
void athread_system_finalize(void);

// 检查是否支持Athread
int athread_is_available(void);

#endif // FENGWU_ATHREAD_UTILS_H
