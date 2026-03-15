/**
 * FengWu 内存池实现 - Best-Fit Free List Allocator
 * 
 * 特性：
 * - 支持真正的内存回收和重用
 * - Best-Fit 策略减少内存碎片
 * - 相邻空闲块自动合并
 * - 所有分配按64字节对齐
 * - 线程安全（OpenMP critical section）
 */

#include "fengwu_mem.h"
#include "fengwu_log.h"
#include "arch_config.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#if defined(ARCH_920F) || defined(ARCH_X86)
#include <numa.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#define FENGWU_MEM_ALIGN 64
#define FENGWU_MEM_DEFAULT_SIZE ((size_t)8ULL * 1024 * 1024 * 1024)  /* 8 GB */
// #define FENGWU_MEM_DEFAULT_SIZE ((size_t)16ULL * 1024 * 1024 * 1024)  /* 16 GB */
#define BLOCK_MAGIC 0xFE9A7B3C  /* 用于检测内存损坏 */

/* 内存块头部结构 - 放在每个分配块的前面 */
typedef struct BlockHeader {
    uint32_t magic;              /* 魔数，用于校验 */
    uint32_t is_free;            /* 是否空闲 */
    size_t   size;               /* 数据区大小（不含头部） */
    struct BlockHeader* prev;    /* 物理上的前一个块 */
    struct BlockHeader* next;    /* 物理上的后一个块 */
    struct BlockHeader* next_free; /* 空闲链表中的下一个 */
    struct BlockHeader* prev_free; /* 空闲链表中的上一个 */
} BlockHeader;

/* 头部大小对齐到64字节 */
#define HEADER_SIZE (((sizeof(BlockHeader) + FENGWU_MEM_ALIGN - 1) / FENGWU_MEM_ALIGN) * FENGWU_MEM_ALIGN)
#define MIN_BLOCK_SIZE 64  /* 最小数据区大小 */

typedef struct {
    void*        base;           /* 原始分配指针 */
    char*        aligned_base;   /* 对齐后的起始地址 */
    size_t       total_size;     /* 池总大小 */
    size_t       used_size;      /* 已使用大小（含头部） */
    int          numa_node;      /* NUMA节点 */
    int          initialized;
    BlockHeader* first_block;    /* 第一个物理块 */
    BlockHeader* free_list;      /* 空闲链表头 */
    size_t       alloc_count;    /* 分配次数统计 */
    size_t       free_count;     /* 释放次数统计 */
    size_t       coalesce_count; /* 合并次数统计 */
} FengWuMemPool;

static FengWuMemPool g_pool = {0};

/* 对齐辅助 */
static inline size_t align_up(size_t val, size_t alignment) {
    return (val + alignment - 1) & ~(alignment - 1);
}

/* 从空闲链表移除块 */
static void remove_from_free_list(BlockHeader* block) {
    if (block->prev_free) {
        block->prev_free->next_free = block->next_free;
    } else {
        g_pool.free_list = block->next_free;
    }
    if (block->next_free) {
        block->next_free->prev_free = block->prev_free;
    }
    block->next_free = NULL;
    block->prev_free = NULL;
}

/* 添加块到空闲链表头部 */
static void add_to_free_list(BlockHeader* block) {
    block->next_free = g_pool.free_list;
    block->prev_free = NULL;
    if (g_pool.free_list) {
        g_pool.free_list->prev_free = block;
    }
    g_pool.free_list = block;
}

/* 尝试合并相邻的空闲块 */
static void coalesce_block(BlockHeader* block) {
    /* 向后合并 */
    while (block->next && block->next->is_free) {
        BlockHeader* next = block->next;
        remove_from_free_list(next);
        
        /* 合并大小：next的头部 + next的数据区 */
        block->size += HEADER_SIZE + next->size;
        block->next = next->next;
        if (next->next) {
            next->next->prev = block;
        }
        
        /* 清除被合并块的magic防止误用 */
        next->magic = 0;
        g_pool.coalesce_count++;
    }
    
    /* 向前合并 */
    while (block->prev && block->prev->is_free) {
        BlockHeader* prev = block->prev;
        remove_from_free_list(block);
        
        prev->size += HEADER_SIZE + block->size;
        prev->next = block->next;
        if (block->next) {
            block->next->prev = prev;
        }
        
        block->magic = 0;
        block = prev;
        g_pool.coalesce_count++;
    }
}

/* Best-Fit 查找：找到能容纳请求大小的最小空闲块 */
static BlockHeader* find_best_fit(size_t size) {
    BlockHeader* best = NULL;
    size_t best_size = (size_t)-1;
    
    for (BlockHeader* curr = g_pool.free_list; curr != NULL; curr = curr->next_free) {
        if (curr->size >= size && curr->size < best_size) {
            best = curr;
            best_size = curr->size;
            /* 完美匹配直接返回 */
            if (best_size == size) break;
        }
    }
    return best;
}

/* 分割块：如果块太大，分割出需要的部分 */
static void split_block(BlockHeader* block, size_t size) {
    size_t remaining = block->size - size;
    
    /* 只有剩余空间足够容纳一个新块时才分割 */
    if (remaining >= HEADER_SIZE + MIN_BLOCK_SIZE) {
        BlockHeader* new_block = (BlockHeader*)((char*)block + HEADER_SIZE + size);
        new_block->magic = BLOCK_MAGIC;
        new_block->is_free = 1;
        new_block->size = remaining - HEADER_SIZE;
        new_block->prev = block;
        new_block->next = block->next;
        new_block->next_free = NULL;
        new_block->prev_free = NULL;
        
        if (block->next) {
            block->next->prev = new_block;
        }
        block->next = new_block;
        block->size = size;
        
        add_to_free_list(new_block);
    }
}

int fengwu_mem_init(size_t pool_size_bytes, int numa_node) {
    if (g_pool.initialized) {
        fengwu_mem_destroy();
    }

    size_t size = pool_size_bytes > 0 ? pool_size_bytes : FENGWU_MEM_DEFAULT_SIZE;
    size_t alloc_size = size + FENGWU_MEM_ALIGN;

    void* base = NULL;
    g_pool.numa_node = numa_node;

#if defined(ARCH_920F) || defined(ARCH_X86)
    if (numa_node >= 0) {
        base = numa_alloc_onnode(alloc_size, numa_node);
    } else {
        base = malloc(alloc_size);
    }
#else
    {
        void* aligned = NULL;
        int ret = posix_memalign(&aligned, FENGWU_MEM_ALIGN, alloc_size);
        if (ret == 0) {
            base = aligned;
        }
    }
#endif

    if (!base) {
        fengwu_eprintf("ERROR: fengwu_mem_init failed to allocate %.2f GB memory pool\n",
                        (double)size / (1024.0 * 1024.0 * 1024.0));
        return -1;
    }

    uintptr_t raw = (uintptr_t)base;
    uintptr_t aligned = (raw + FENGWU_MEM_ALIGN - 1) & ~((uintptr_t)FENGWU_MEM_ALIGN - 1);

    g_pool.base = base;
    g_pool.aligned_base = (char*)aligned;
    g_pool.total_size = size;
    g_pool.used_size = 0;
    g_pool.initialized = 1;
    g_pool.alloc_count = 0;
    g_pool.free_count = 0;
    g_pool.coalesce_count = 0;

    /* 初始化第一个大块覆盖整个池 */
    BlockHeader* first = (BlockHeader*)g_pool.aligned_base;
    first->magic = BLOCK_MAGIC;
    first->is_free = 1;
    first->size = size - HEADER_SIZE;
    first->prev = NULL;
    first->next = NULL;
    first->next_free = NULL;
    first->prev_free = NULL;
    
    g_pool.first_block = first;
    g_pool.free_list = first;

    fengwu_printf("[MEMPOOL] Initialized: %.2f GB pool at %p (NUMA node %d) - Free List Allocator\n",
                  (double)size / (1024.0 * 1024.0 * 1024.0), (void*)aligned, numa_node);
    return 0;
}

void* fengwu_malloc(size_t size) {
    if (!g_pool.initialized || size == 0) {
        if (!g_pool.initialized && size > 0) {
            return malloc(size);
        }
        return NULL;
    }

    size_t aligned_size = align_up(size, FENGWU_MEM_ALIGN);
    void* result = NULL;

#ifdef _OPENMP
    #pragma omp critical(fengwu_mem)
#endif
    {
        BlockHeader* block = find_best_fit(aligned_size);
        
        if (block) {
            remove_from_free_list(block);
            split_block(block, aligned_size);
            block->is_free = 0;
            g_pool.used_size += HEADER_SIZE + block->size;
            g_pool.alloc_count++;
            result = (char*)block + HEADER_SIZE;
        }
    }

    if (!result) {
        fengwu_eprintf("ERROR: fengwu_malloc: pool exhausted (used %.2f GB / %.2f GB, requested %zu bytes)\n",
                        (double)g_pool.used_size / (1024.0 * 1024.0 * 1024.0),
                        (double)g_pool.total_size / (1024.0 * 1024.0 * 1024.0),
                        size);
    }
    return result;
}

void* fengwu_calloc(size_t count, size_t elem_size) {
    size_t total = count * elem_size;
    void* ptr = fengwu_malloc(total);
    if (ptr) {
        memset(ptr, 0, total);
    }
    return ptr;
}

void fengwu_free(void* ptr) {
    if (!ptr || !g_pool.initialized) return;
    
    /* 检查指针是否在池范围内 */
    if ((char*)ptr < g_pool.aligned_base || 
        (char*)ptr >= g_pool.aligned_base + g_pool.total_size) {
        /* 不在池内，可能是fallback到系统malloc的，用系统free */
        free(ptr);
        return;
    }

    BlockHeader* block = (BlockHeader*)((char*)ptr - HEADER_SIZE);
    
#ifdef _OPENMP
    #pragma omp critical(fengwu_mem)
#endif
    {
        /* 校验magic */
        if (block->magic != BLOCK_MAGIC) {
            fengwu_eprintf("ERROR: fengwu_free: invalid block or double free at %p\n", ptr);
        } else if (block->is_free) {
            fengwu_eprintf("ERROR: fengwu_free: double free detected at %p\n", ptr);
        } else {
            block->is_free = 1;
            g_pool.used_size -= HEADER_SIZE + block->size;
            g_pool.free_count++;
            
            add_to_free_list(block);
            coalesce_block(block);
        }
    }
}

void fengwu_free_sized(void* ptr, size_t size) {
    (void)size;
    fengwu_free(ptr);
}

void fengwu_mem_destroy(void) {
    if (!g_pool.initialized) return;

    fengwu_printf("[MEMPOOL] Destroying: used %.2f GB / %.2f GB (%.1f%%)\n",
                  (double)g_pool.used_size / (1024.0 * 1024.0 * 1024.0),
                  (double)g_pool.total_size / (1024.0 * 1024.0 * 1024.0),
                  (double)g_pool.used_size / (double)g_pool.total_size * 100.0);
    fengwu_printf("[MEMPOOL] Stats: allocs=%zu, frees=%zu, coalesces=%zu\n",
                  g_pool.alloc_count, g_pool.free_count, g_pool.coalesce_count);

#if defined(ARCH_920F) || defined(ARCH_X86)
    if (g_pool.numa_node >= 0) {
        numa_free(g_pool.base, g_pool.total_size + FENGWU_MEM_ALIGN);
    } else {
        free(g_pool.base);
    }
#else
    free(g_pool.base);
#endif

    memset(&g_pool, 0, sizeof(g_pool));
}

size_t fengwu_mem_get_used(void) {
    return g_pool.used_size;
}

size_t fengwu_mem_get_total(void) {
    return g_pool.total_size;
}
