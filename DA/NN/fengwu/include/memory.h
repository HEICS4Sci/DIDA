#ifndef FENGWU_MEMORY_H
#define FENGWU_MEMORY_H

#include <stddef.h>
#include <stdint.h>

// 内存池配置
typedef struct {
    size_t ddr_pool_size;    // DDR内存池大小
    size_t hbm_pool_size;    // HBM内存池大小
    int32_t numa_nodes;      // NUMA节点数
} MemoryConfig;

// 内存分配器
typedef struct {
    void* ddr_pools[16];     // 每个NUMA的DDR内存池
    void* hbm_pools[16];     // 每个NUMA的HBM内存池
    size_t ddr_used[16];     // DDR已使用大小
    size_t hbm_used[16];     // HBM已使用大小
    MemoryConfig config;
} MemoryAllocator;

// 初始化和销毁
MemoryAllocator* memory_allocator_create(const MemoryConfig* config);
void memory_allocator_destroy(MemoryAllocator* allocator);

// 内存分配 (NUMA感知)
void* memory_alloc_ddr(MemoryAllocator* allocator, size_t size, int32_t numa_node);
void* memory_alloc_hbm(MemoryAllocator* allocator, size_t size, int32_t numa_node);
void memory_free(MemoryAllocator* allocator, void* ptr, int32_t numa_node);

// 内存对齐分配 (用于向量化)
void* memory_alloc_aligned(size_t size, size_t alignment, int32_t numa_node);
void memory_free_aligned(void* ptr);

// 内存预取和刷新
void memory_prefetch(const void* addr, size_t size);
void memory_flush(const void* addr, size_t size);

// NUMA绑定
int memory_bind_numa(int32_t numa_node);
int memory_get_current_numa();

#endif // FENGWU_MEMORY_H
