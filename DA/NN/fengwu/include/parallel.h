#ifndef FENGWU_PARALLEL_H
#define FENGWU_PARALLEL_H

#include <stdint.h>
#include <omp.h>

// 并行配置
typedef struct {
    int32_t num_threads;         // 总线程数
    int32_t num_numa_nodes;      // NUMA节点数
    int32_t threads_per_numa;    // 每个NUMA的线程数
    int32_t enable_nested;       // 是否启用嵌套并行
} ParallelConfig;

// 线程池
typedef struct {
    ParallelConfig config;
    int32_t* thread_numa_map;    // 线程到NUMA的映射
    omp_lock_t* locks;           // 每个NUMA的锁
} ThreadPool;

// 初始化和销毁
ThreadPool* thread_pool_create(const ParallelConfig* config);
void thread_pool_destroy(ThreadPool* pool);

// 线程绑定
void thread_bind_to_numa(int32_t numa_node);
void thread_bind_to_core(int32_t core_id);

// 并行执行
typedef void (*ParallelFunc)(void* args, int32_t thread_id, int32_t num_threads);
void parallel_execute(ThreadPool* pool, ParallelFunc func, void* args);

// NUMA感知的并行循环
#define PARALLEL_FOR_NUMA(pool, numa_node, start, end, body) \
    _Pragma("omp parallel for num_threads(pool->config.threads_per_numa)") \
    for (int64_t i = start; i < end; i++) { \
        body \
    }

// 数据并行 (按NUMA分割)
typedef struct {
    int64_t start;
    int64_t end;
    int32_t numa_node;
} DataPartition;

void parallel_partition_data(int64_t total_size, int32_t num_partitions, DataPartition* partitions);

// 流水线并行
typedef struct {
    int32_t num_stages;
    void** stage_data;
    int32_t current_stage;
} Pipeline;

Pipeline* pipeline_create(int32_t num_stages);
void pipeline_destroy(Pipeline* pipeline);
void pipeline_execute_stage(Pipeline* pipeline, int32_t stage_id, ParallelFunc func, void* args);

#endif // FENGWU_PARALLEL_H
