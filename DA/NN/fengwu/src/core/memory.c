#define _GNU_SOURCE
#include "memory.h"
#include "arch_config.h"
#include <stdlib.h>
#include <string.h>
#include <sched.h>
#include <stdio.h>

#if defined(USE_ONEDNN)
// ===================== 920F平台：使用NUMA =====================
#include <numa.h>
#include <numaif.h>

MemoryAllocator* memory_allocator_create(const MemoryConfig* config) {
    MemoryAllocator* allocator = (MemoryAllocator*)malloc(sizeof(MemoryAllocator));
    if (!allocator) return NULL;
    
    allocator->config = *config;
    memset(allocator->ddr_pools, 0, sizeof(allocator->ddr_pools));
    memset(allocator->hbm_pools, 0, sizeof(allocator->hbm_pools));
    memset(allocator->ddr_used, 0, sizeof(allocator->ddr_used));
    memset(allocator->hbm_used, 0, sizeof(allocator->hbm_used));
    
    // 为每个NUMA节点预分配内存池
    for (int32_t i = 0; i < config->numa_nodes; i++) {
        if (config->ddr_pool_size > 0) {
            allocator->ddr_pools[i] = numa_alloc_onnode(config->ddr_pool_size, i);
        }
        if (config->hbm_pool_size > 0) {
            // HBM分配 (需要特殊API)
            allocator->hbm_pools[i] = numa_alloc_onnode(config->hbm_pool_size, i);
        }
    }
    
    return allocator;
}

void memory_allocator_destroy(MemoryAllocator* allocator) {
    if (!allocator) return;
    
    for (int32_t i = 0; i < allocator->config.numa_nodes; i++) {
        if (allocator->ddr_pools[i]) {
            numa_free(allocator->ddr_pools[i], allocator->config.ddr_pool_size);
        }
        if (allocator->hbm_pools[i]) {
            numa_free(allocator->hbm_pools[i], allocator->config.hbm_pool_size);
        }
    }
    
    free(allocator);
}

void* memory_alloc_ddr(MemoryAllocator* allocator, size_t size, int32_t numa_node) {
    if (numa_node < 0 || numa_node >= allocator->config.numa_nodes) {
        return malloc(size);
    }
    
    // 简单的bump allocator
    if (allocator->ddr_used[numa_node] + size <= allocator->config.ddr_pool_size) {
        void* ptr = (char*)allocator->ddr_pools[numa_node] + allocator->ddr_used[numa_node];
        allocator->ddr_used[numa_node] += size;
        return ptr;
    }
    
    // 池满了，直接分配
    return numa_alloc_onnode(size, numa_node);
}

void* memory_alloc_hbm(MemoryAllocator* allocator, size_t size, int32_t numa_node) {
    if (numa_node < 0 || numa_node >= allocator->config.numa_nodes) {
        return malloc(size);
    }
    
    if (allocator->hbm_used[numa_node] + size <= allocator->config.hbm_pool_size) {
        void* ptr = (char*)allocator->hbm_pools[numa_node] + allocator->hbm_used[numa_node];
        allocator->hbm_used[numa_node] += size;
        return ptr;
    }
    
    return numa_alloc_onnode(size, numa_node);
}

void* memory_alloc_aligned(size_t size, size_t alignment, int32_t numa_node) {
    void* ptr = NULL;
    if (numa_node >= 0) {
        ptr = numa_alloc_onnode(size + alignment, numa_node);
        if (ptr) {
            size_t offset = ((size_t)ptr) % alignment;
            if (offset != 0) {
                ptr = (char*)ptr + (alignment - offset);
            }
        }
    } else {
        posix_memalign(&ptr, alignment, size);
    }
    return ptr;
}

void memory_prefetch(const void* addr, size_t size) {
    // ARM SVE prefetch指令
    #ifdef __ARM_FEATURE_SVE
    const char* p = (const char*)addr;
    for (size_t i = 0; i < size; i += 64) {
        __builtin_prefetch(p + i, 0, 3);
    }
    #endif
}

void memory_flush(const void* addr, size_t size) {
    // 缓存刷新
    #ifdef __ARM_FEATURE_SVE
    const char* p = (const char*)addr;
    for (size_t i = 0; i < size; i += 64) {
        __asm__ volatile("dc cvac, %0" : : "r"(p + i) : "memory");
    }
    #endif
}

int memory_bind_numa(int32_t numa_node) {
    if (numa_available() < 0) return -1;
    
    struct bitmask* mask = numa_allocate_nodemask();
    numa_bitmask_setbit(mask, numa_node);
    numa_bind(mask);
    numa_free_nodemask(mask);
    
    return 0;
}

int memory_get_current_numa() {
    return numa_node_of_cpu(sched_getcpu());
}

#elif defined(USE_SWDNN)
// ===================== SW平台：移除NUMA支持 =====================

MemoryAllocator* memory_allocator_create(const MemoryConfig* config) {
    MemoryAllocator* allocator = (MemoryAllocator*)malloc(sizeof(MemoryAllocator));
    if (!allocator) return NULL;
    
    allocator->config = *config;
    memset(allocator->ddr_pools, 0, sizeof(allocator->ddr_pools));
    memset(allocator->hbm_pools, 0, sizeof(allocator->hbm_pools));
    memset(allocator->ddr_used, 0, sizeof(allocator->ddr_used));
    memset(allocator->hbm_used, 0, sizeof(allocator->hbm_used));
    
    // 不预分配大内存池，改为按需分配
    // 这样避免单次分配64GB失败的问题
    // 每次分配时会使用64字节对齐，满足申威从核LDM访问要求
    
    fprintf(stderr, "Memory allocator created: on-demand allocation mode (64-byte aligned)\n");
    fprintf(stderr, "  DDR pool size: %.2f GB per node\n", config->ddr_pool_size / (1024.0 * 1024.0 * 1024.0));
    fprintf(stderr, "  HBM pool size: %.2f GB per node\n", config->hbm_pool_size / (1024.0 * 1024.0 * 1024.0));
    
    return allocator;
}

void memory_allocator_destroy(MemoryAllocator* allocator) {
    if (!allocator) return;
    
    for (int32_t i = 0; i < allocator->config.numa_nodes; i++) {
        if (allocator->ddr_pools[i]) {
            free(allocator->ddr_pools[i]);
        }
        if (allocator->hbm_pools[i]) {
            free(allocator->hbm_pools[i]);
        }
    }
    
    free(allocator);
}

void* memory_alloc_ddr(MemoryAllocator* allocator, size_t size, int32_t numa_node) {
    // 按需分配模式：直接使用64字节对齐分配
    // 这样避免预分配大内存池失败的问题
    (void)allocator;  // 不再使用预分配的pool
    
    // 使用64字节对齐的分配，满足申威从核LDM访问要求
    return memory_alloc_aligned(size, 64, numa_node);
}

void* memory_alloc_hbm(MemoryAllocator* allocator, size_t size, int32_t numa_node) {
    // 按需分配模式：直接使用64字节对齐分配
    (void)allocator;  // 不再使用预分配的pool
    
    // 使用64字节对齐的分配，满足申威从核LDM访问要求
    return memory_alloc_aligned(size, 64, numa_node);
}

void* memory_alloc_aligned(size_t size, size_t alignment, int32_t numa_node) {
    void* ptr = NULL;
    (void)numa_node;  // Suppress unused parameter warning
    
    // 申威从核要求至少16字节对齐，推荐64字节对齐
    // 确保对齐值至少为64字节以满足从核LDM访问要求
    if (alignment < 64) {
        alignment = 64;
    }
    
    // 确保size也是对齐值的倍数，这对从核DMA传输很重要
    size_t aligned_size = (size + alignment - 1) & ~(alignment - 1);
    
    int ret = posix_memalign(&ptr, alignment, aligned_size);
    if (ret != 0 || ptr == NULL) {
        fprintf(stderr, "ERROR: posix_memalign failed: ret=%d, size=%zu, alignment=%zu\n", 
                ret, aligned_size, alignment);
        return NULL;
    }
    
    return ptr;
}

void memory_prefetch(const void* addr, size_t size) {
    // Prefetch disabled on Sunway platform
    (void)addr;
    (void)size;
}

void memory_flush(const void* addr, size_t size) {
    // Cache flush disabled on Sunway platform
    (void)addr;
    (void)size;
}

int memory_bind_numa(int32_t numa_node) {
    // NUMA binding disabled on Sunway platform
    (void)numa_node;
    return 0;
}

int memory_get_current_numa() {
    // Always return 0 on Sunway platform
    return 0;
}

#else
#error "No memory implementation selected. Please define USE_ONEDNN or USE_SWDNN"
#endif

// ===================== 架构无关的实现 =====================
void memory_free_aligned(void* ptr) {
    if (ptr) free(ptr);
}
