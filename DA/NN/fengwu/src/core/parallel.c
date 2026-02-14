#define _GNU_SOURCE
#include "parallel.h"
#include "arch_config.h"
#include <stdlib.h>
#include <sched.h>

#if defined(USE_ONEDNN)
// ===================== 920F平台：使用NUMA =====================
#include <numa.h>

ThreadPool* thread_pool_create(const ParallelConfig* config) {
    ThreadPool* pool = (ThreadPool*)malloc(sizeof(ThreadPool));
    if (!pool) return NULL;
    
    pool->config = *config;
    
    // 创建线程到NUMA的映射
    pool->thread_numa_map = (int32_t*)malloc(config->num_threads * sizeof(int32_t));
    for (int32_t i = 0; i < config->num_threads; i++) {
        pool->thread_numa_map[i] = i / config->threads_per_numa;
    }
    
    // 创建锁
    pool->locks = (omp_lock_t*)malloc(config->num_numa_nodes * sizeof(omp_lock_t));
    for (int32_t i = 0; i < config->num_numa_nodes; i++) {
        omp_init_lock(&pool->locks[i]);
    }
    
    // 设置OpenMP参数
    // 优先使用环境变量 OMP_NUM_THREADS（mpirun 会传递）
    // 如果没有设置环境变量，才使用配置的值
    const char* omp_num_threads_env = getenv("OMP_NUM_THREADS");
    if (omp_num_threads_env != NULL) {
        int env_threads = atoi(omp_num_threads_env);
        if (env_threads > 0) {
            omp_set_num_threads(env_threads);
        } else {
            omp_set_num_threads(config->num_threads);
        }
    } else {
        omp_set_num_threads(config->num_threads);
    }
    omp_set_nested(config->enable_nested);
    
    return pool;
}

void thread_bind_to_numa(int32_t numa_node) {
    if (numa_available() < 0) return;
    
    struct bitmask* mask = numa_allocate_cpumask();
    numa_node_to_cpus(numa_node, mask);
    numa_sched_setaffinity(0, mask);
    numa_free_cpumask(mask);
}

void parallel_execute(ThreadPool* pool, ParallelFunc func, void* args) {
    #pragma omp parallel num_threads(pool->config.num_threads)
    {
        int32_t thread_id = omp_get_thread_num();
        int32_t numa_node = pool->thread_numa_map[thread_id];
        
        // 绑定线程到NUMA
        thread_bind_to_numa(numa_node);
        
        // 执行函数
        func(args, thread_id, pool->config.num_threads);
    }
}

void parallel_partition_data(int64_t total_size, int32_t num_partitions, DataPartition* partitions) {
    int64_t chunk_size = (total_size + num_partitions - 1) / num_partitions;
    
    for (int32_t i = 0; i < num_partitions; i++) {
        partitions[i].start = i * chunk_size;
        partitions[i].end = (i + 1) * chunk_size;
        if (partitions[i].end > total_size) {
            partitions[i].end = total_size;
        }
        partitions[i].numa_node = i % numa_num_configured_nodes();
    }
}

#elif defined(USE_SWDNN)
// ===================== SW平台：移除NUMA支持 =====================

ThreadPool* thread_pool_create(const ParallelConfig* config) {
    ThreadPool* pool = (ThreadPool*)malloc(sizeof(ThreadPool));
    if (!pool) return NULL;
    
    pool->config = *config;
    
    // 创建线程到NUMA的映射（保留字段但不使用）
    pool->thread_numa_map = (int32_t*)malloc(config->num_threads * sizeof(int32_t));
    for (int32_t i = 0; i < config->num_threads; i++) {
        pool->thread_numa_map[i] = i / config->threads_per_numa;
    }
    
    // 创建锁
    pool->locks = (omp_lock_t*)malloc(config->num_numa_nodes * sizeof(omp_lock_t));
    for (int32_t i = 0; i < config->num_numa_nodes; i++) {
        omp_init_lock(&pool->locks[i]);
    }
    
    // 设置OpenMP参数
    omp_set_num_threads(config->num_threads);
    omp_set_nested(config->enable_nested);
    
    return pool;
}

void thread_bind_to_numa(int32_t numa_node) {
    // NUMA binding disabled on Sunway platform
    (void)numa_node;  // Suppress unused parameter warning
}

void parallel_execute(ThreadPool* pool, ParallelFunc func, void* args) {
    #pragma omp parallel num_threads(pool->config.num_threads)
    {
        int32_t thread_id = omp_get_thread_num();
        int32_t numa_node = pool->thread_numa_map[thread_id];
        
        // NUMA binding disabled on Sunway platform
        // thread_bind_to_numa(numa_node);
        (void)numa_node;  // Suppress unused variable warning
        
        // 执行函数
        func(args, thread_id, pool->config.num_threads);
    }
}

void parallel_partition_data(int64_t total_size, int32_t num_partitions, DataPartition* partitions) {
    int64_t chunk_size = (total_size + num_partitions - 1) / num_partitions;
    
    for (int32_t i = 0; i < num_partitions; i++) {
        partitions[i].start = i * chunk_size;
        partitions[i].end = (i + 1) * chunk_size;
        if (partitions[i].end > total_size) {
            partitions[i].end = total_size;
        }
        // NUMA node assignment disabled on Sunway platform
        partitions[i].numa_node = 0;
    }
}

#else
#error "No parallel implementation selected. Please define USE_ONEDNN or USE_SWDNN"
#endif

// ===================== 架构无关的实现 =====================
void thread_pool_destroy(ThreadPool* pool) {
    if (!pool) return;
    
    for (int32_t i = 0; i < pool->config.num_numa_nodes; i++) {
        omp_destroy_lock(&pool->locks[i]);
    }
    
    free(pool->thread_numa_map);
    free(pool->locks);
    free(pool);
}

void thread_bind_to_core(int32_t core_id) {
    cpu_set_t cpuset;
    CPU_ZERO(&cpuset);
    CPU_SET(core_id, &cpuset);
    sched_setaffinity(0, sizeof(cpu_set_t), &cpuset);
}

Pipeline* pipeline_create(int32_t num_stages) {
    Pipeline* pipeline = (Pipeline*)malloc(sizeof(Pipeline));
    if (!pipeline) return NULL;
    
    pipeline->num_stages = num_stages;
    pipeline->stage_data = (void**)calloc(num_stages, sizeof(void*));
    pipeline->current_stage = 0;
    
    return pipeline;
}

void pipeline_destroy(Pipeline* pipeline) {
    if (!pipeline) return;
    free(pipeline->stage_data);
    free(pipeline);
}

void pipeline_execute_stage(Pipeline* pipeline, int32_t stage_id, ParallelFunc func, void* args) {
    if (stage_id < 0 || stage_id >= pipeline->num_stages) return;
    
    pipeline->stage_data[stage_id] = args;
    
    // 简单的流水线执行
    #pragma omp task
    {
        func(args, stage_id, pipeline->num_stages);
    }
    
    pipeline->current_stage = (stage_id + 1) % pipeline->num_stages;
}
