/**
 * FengWu 内存池实现 - Best-Fit Free List Allocator
 *
 * 特性：
 * - 双池设计：DDR池（普通NUMA分配）+ HBM池（hugepage mmap分配）
 * - Best-Fit 策略减少内存碎片
 * - 相邻空闲块自动合并
 * - 所有分配按64字节对齐
 * - 线程安全（OpenMP critical section）
 *
 * HBM池分配方式：
 * - MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB | MAP_NORESERVE + mbind(MPOL_BIND)
 *   分配顺序：set_mempolicy(MPOL_BIND) → mmap → set_mempolicy(DEFAULT)
 *            → mbind(MPOL_BIND) → memset（手动 first touch）
 *   MAP_NORESERVE 跳过全局 resv_huge_pages 竞争，避免多进程并发时 ENOMEM。
 *   安全性由 read_free_hugepages 预检 + set_mempolicy + mbind 保证。
 */

#include "fengwu_mem.h"
#include "fengwu_log.h"
#include "arch_config.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <errno.h>

#if defined(USE_ONEDNN)
#include <numa.h>
#include <numaif.h>
#include <sys/mman.h>
#include <signal.h>
#include <setjmp.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#define FENGWU_MEM_ALIGN        64
#define FENGWU_MEM_DEFAULT_SIZE ((size_t)8ULL  * 1024 * 1024 * 1024)  /* 8 GB DDR */
#define FENGWU_HBM_DEFAULT_SIZE ((size_t)2ULL * 1024 * 1024 * 1024)   /* 2 GB HBM */
#define FENGWU_HUGEPAGE_SIZE    ((size_t)2ULL  * 1024 * 1024)          /* 2 MB */
#define BLOCK_MAGIC             0xFE9A7B3C

/* HBM节点偏移：深超二期C2平台，HBM节点 = DDR节点 + 16 */
#define HBM_NODE_OFFSET 16

/* ------------------------------------------------------------------ */
/*  内存块头部                                                          */
/* ------------------------------------------------------------------ */
typedef struct BlockHeader {
    uint32_t magic;
    uint32_t is_free;
    size_t   size;               /* 数据区大小（不含头部） */
    struct BlockHeader* prev;
    struct BlockHeader* next;
    struct BlockHeader* next_free;
    struct BlockHeader* prev_free;
} BlockHeader;

#define HEADER_SIZE (((sizeof(BlockHeader) + FENGWU_MEM_ALIGN - 1) / FENGWU_MEM_ALIGN) * FENGWU_MEM_ALIGN)
#define MIN_BLOCK_SIZE 64

/* ------------------------------------------------------------------ */
/*  池结构体                                                            */
/* ------------------------------------------------------------------ */
typedef enum {
    POOL_ALLOC_NUMA,    /* numa_alloc_onnode / malloc */
    POOL_ALLOC_HUGEPAGE /* mmap MAP_HUGETLB + mbind   */
} PoolAllocType;

typedef struct {
    void*         base;          /* 原始分配指针（hugepage时 == aligned_base） */
    char*         aligned_base;
    size_t        total_size;    /* mmap/alloc时请求的总大小（已对齐） */
    size_t        used_size;
    int           numa_node;
    int           initialized;
    PoolAllocType alloc_type;
    BlockHeader*  first_block;
    BlockHeader*  free_list;
    size_t        alloc_count;
    size_t        free_count;
    size_t        coalesce_count;
} FengWuMemPool;

static FengWuMemPool g_pool     = {0};  /* DDR池 */
static FengWuMemPool g_hbm_pool = {0};  /* HBM池 */

/* ------------------------------------------------------------------ */
/*  工具函数                                                            */
/* ------------------------------------------------------------------ */
static inline size_t align_up(size_t val, size_t alignment) {
    return (val + alignment - 1) & ~(alignment - 1);
}

/* ------------------------------------------------------------------ */
/*  Free-list 操作（泛化到任意池）                                      */
/* ------------------------------------------------------------------ */
static void pool_remove_from_free_list(FengWuMemPool* pool, BlockHeader* block) {
    if (block->prev_free) {
        block->prev_free->next_free = block->next_free;
    } else {
        pool->free_list = block->next_free;
    }
    if (block->next_free) {
        block->next_free->prev_free = block->prev_free;
    }
    block->next_free = NULL;
    block->prev_free = NULL;
}

static void pool_add_to_free_list(FengWuMemPool* pool, BlockHeader* block) {
    block->next_free = pool->free_list;
    block->prev_free = NULL;
    if (pool->free_list) {
        pool->free_list->prev_free = block;
    }
    pool->free_list = block;
}

static void pool_coalesce(FengWuMemPool* pool, BlockHeader* block) {
    while (block->next && block->next->is_free) {
        BlockHeader* next = block->next;
        pool_remove_from_free_list(pool, next);
        block->size += HEADER_SIZE + next->size;
        block->next = next->next;
        if (next->next) next->next->prev = block;
        next->magic = 0;
        pool->coalesce_count++;
    }
    while (block->prev && block->prev->is_free) {
        BlockHeader* prev = block->prev;
        pool_remove_from_free_list(pool, block);
        prev->size += HEADER_SIZE + block->size;
        prev->next = block->next;
        if (block->next) block->next->prev = prev;
        block->magic = 0;
        block = prev;
        pool->coalesce_count++;
    }
}

static BlockHeader* pool_find_best_fit(FengWuMemPool* pool, size_t size) {
    BlockHeader* best = NULL;
    size_t best_size = (size_t)-1;
    for (BlockHeader* curr = pool->free_list; curr != NULL; curr = curr->next_free) {
        if (curr->size >= size && curr->size < best_size) {
            best = curr;
            best_size = curr->size;
            if (best_size == size) break;
        }
    }
    return best;
}

static void pool_split_block(FengWuMemPool* pool, BlockHeader* block, size_t size) {
    size_t remaining = block->size - size;
    if (remaining >= HEADER_SIZE + MIN_BLOCK_SIZE) {
        BlockHeader* nb = (BlockHeader*)((char*)block + HEADER_SIZE + size);
        nb->magic      = BLOCK_MAGIC;
        nb->is_free    = 1;
        nb->size       = remaining - HEADER_SIZE;
        nb->prev       = block;
        nb->next       = block->next;
        nb->next_free  = NULL;
        nb->prev_free  = NULL;
        if (block->next) block->next->prev = nb;
        block->next = nb;
        block->size = size;
        pool_add_to_free_list(pool, nb);
    }
}

/* 初始化池的 free-list（物理内存已分配好，base/aligned_base/total_size已填好） */
static void pool_init_freelist(FengWuMemPool* pool) {
    pool->used_size     = 0;
    pool->alloc_count   = 0;
    pool->free_count    = 0;
    pool->coalesce_count= 0;

    BlockHeader* first = (BlockHeader*)pool->aligned_base;
    first->magic      = BLOCK_MAGIC;
    first->is_free    = 1;
    first->size       = pool->total_size - HEADER_SIZE;
    first->prev       = NULL;
    first->next       = NULL;
    first->next_free  = NULL;
    first->prev_free  = NULL;

    pool->first_block = first;
    pool->free_list   = first;
}

/* 通用 malloc/free */
static void* pool_malloc(FengWuMemPool* pool, size_t size) {
    if (!pool->initialized || size == 0) return NULL;
    size_t aligned_size = align_up(size, FENGWU_MEM_ALIGN);
    void* result = NULL;
#ifdef _OPENMP
    #pragma omp critical(fengwu_mem)
#endif
    {
        BlockHeader* block = pool_find_best_fit(pool, aligned_size);
        if (block) {
            pool_remove_from_free_list(pool, block);
            pool_split_block(pool, block, aligned_size);
            block->is_free = 0;
            pool->used_size += HEADER_SIZE + block->size;
            pool->alloc_count++;
            result = (char*)block + HEADER_SIZE;
        }
    }
    return result;
}

static void pool_free(FengWuMemPool* pool, void* ptr) {
    if (!ptr || !pool->initialized) return;
    if ((char*)ptr < pool->aligned_base ||
        (char*)ptr >= pool->aligned_base + pool->total_size) return; /* 不属于此池 */

    BlockHeader* block = (BlockHeader*)((char*)ptr - HEADER_SIZE);
#ifdef _OPENMP
    #pragma omp critical(fengwu_mem)
#endif
    {
        if (block->magic != BLOCK_MAGIC) {
            fengwu_eprintf("ERROR: pool_free: invalid block at %p\n", ptr);
        } else if (block->is_free) {
            fengwu_eprintf("ERROR: pool_free: double free at %p\n", ptr);
        } else {
            block->is_free = 1;
            pool->used_size -= HEADER_SIZE + block->size;
            pool->free_count++;
            pool_add_to_free_list(pool, block);
            pool_coalesce(pool, block);
        }
    }
}

/* ------------------------------------------------------------------ */
/*  HBM hugepage 物理内存分配/释放                                      */
/* ------------------------------------------------------------------ */
#if defined(ARCH_920F)

/* 读取指定 HBM 节点的空闲 hugepage 数量
 * 路径: /sys/devices/system/node/nodeX/hugepages/hugepages-2048kB/free_hugepages
 * 返回空闲页数，读取失败返回 0 */
static size_t read_free_hugepages(int node) {
    char path[256];
    snprintf(path, sizeof(path),
             "/sys/devices/system/node/node%d/hugepages/hugepages-2048kB/free_hugepages",
             node);
    FILE* f = fopen(path, "r");
    if (!f) return 0;
    size_t n = 0;
    fscanf(f, "%zu", &n);
    fclose(f);
    return n;
}

/* 在指定 HBM NUMA 节点上分配 hugepage 内存。
 *
 * 方案1（优先）：hugetlbfs 文件 mmap
 *   set_mempolicy(MPOL_BIND, hbm_node) → open → mmap(MAP_SHARED，无 MAP_POPULATE)
 *   → set_mempolicy(DEFAULT) → mbind(MPOL_BIND) → memset(first touch) → unlink
 *
 *   关键点：
 *   - 不使用 MAP_POPULATE，避免在 mbind 之前触发 page fault
 *   - set_mempolicy 在 mmap 之前设置，作为双保险
 *   - mbind 在 memset 之前设置 VMA 级别的 NUMA 策略
 *   - memset 手动触发 first touch，此时策略已正确
 *   - nodemask 用数组表示，支持 node >= 32（HBM节点16-31）
 *
 * 方案2（fallback）：MAP_HUGETLB | MAP_ANONYMOUS
 *   set_mempolicy → mmap → set_mempolicy(DEFAULT) → mbind → memset
 *   多进程并发时可能因全局 reservation 竞争失败。
 */
#include <unistd.h>

/* ------------------------------------------------------------------ */
/*  SIGBUS 保护：MAP_NORESERVE 下 first-touch 失败时内核发 SIGBUS，     */
/*  用 sigsetjmp/siglongjmp 捕获，让调用方能优雅回退而不是进程崩溃。   */
/* ------------------------------------------------------------------ */
static __thread sigjmp_buf  g_sigbus_jmp;
static __thread volatile int g_sigbus_armed = 0;

static void sigbus_handler(int sig) {
    (void)sig;
    if (g_sigbus_armed) {
        g_sigbus_armed = 0;
        siglongjmp(g_sigbus_jmp, 1);
    }
    /* 未武装时走默认行为（不应发生） */
    signal(SIGBUS, SIG_DFL);
    raise(SIGBUS);
}

/* 返回 0 表示 memset 成功，返回 -1 表示触发了 SIGBUS（物理页不足） */
static int safe_memset_hugepage(void* ptr, size_t size) {
    struct sigaction sa_new, sa_old;
    sa_new.sa_handler = sigbus_handler;
    sigemptyset(&sa_new.sa_mask);
    sa_new.sa_flags = 0;
    sigaction(SIGBUS, &sa_new, &sa_old);

    g_sigbus_armed = 1;
    int ret = 0;
    if (sigsetjmp(g_sigbus_jmp, 1) == 0) {
        memset(ptr, 0, size);
    } else {
        ret = -1;  /* SIGBUS 被捕获，first-touch 失败 */
    }
    g_sigbus_armed = 0;
    sigaction(SIGBUS, &sa_old, NULL);  /* 恢复原 handler */
    return ret;
}

static void* alloc_hugepage_on_node(size_t size, int hbm_node) {
    size_t aligned_size = align_up(size, FENGWU_HUGEPAGE_SIZE);

    /* nodemask 用于 set_mempolicy / mbind
     * 注意：hbm_node 可能 >= 32，需要用数组表示 nodemask */
    unsigned long nodemask[2] = {0, 0};
    if (hbm_node < 64) {
        nodemask[hbm_node / (sizeof(unsigned long) * 8)]
            |= 1UL << (hbm_node % (sizeof(unsigned long) * 8));
    }

    // 只绑定到指定的 hbm_node，因此 maxnode 设置为 hbm_node + 2
    unsigned long maxnode = (unsigned long)(hbm_node + 2);

    /* MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB | MAP_NORESERVE
     *
     * MAP_NORESERVE: 跳过全局 hugepage reservation 计数（resv_huge_pages）。
     *   内核的 reservation 是 per-hstate 全局竞争的，不区分 NUMA 节点。
     *   16 个进程并发 mmap 时，前几个进程耗尽全局 free-resv 后，
     *   后续进程即使本地节点有充足空闲页也会 ENOMEM。
     *   加此标志后 mmap 不做预留，物理页在 memset first-touch 时从绑定节点分配。
     *
     * NUMA 绑定顺序：
     *   set_mempolicy(MPOL_BIND) → mmap → set_mempolicy(DEFAULT)
     *   → mbind(MPOL_BIND) → memset(first-touch)
     *   set_mempolicy 保证 mmap 内部任何 page fault 从正确节点分配（双保险）。
     *   mbind 绑定 VMA，memset 触发 first-touch 时物理页从 hbm_node 分配。
     *
     * 安全性：调用前已通过 read_free_hugepages 确认节点有足够空闲页。
     */
    set_mempolicy(MPOL_BIND, nodemask, maxnode);

    void* ptr = mmap(NULL, aligned_size,
                     PROT_READ | PROT_WRITE,
                     MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB | MAP_NORESERVE,
                     -1, 0);

    set_mempolicy(MPOL_DEFAULT, NULL, 0);

    if (ptr == MAP_FAILED) {
        fengwu_eprintf("ERROR: mmap MAP_HUGETLB failed (size=%.2f GB, node=%d): %s\n",
                       (double)aligned_size / (1024.0*1024.0*1024.0),
                       hbm_node, strerror(errno));
        return NULL;
    }

    if (mbind(ptr, aligned_size, MPOL_BIND, nodemask,
              maxnode, MPOL_MF_STRICT) != 0) {
        fengwu_eprintf("WARNING: mbind to HBM node %d failed: %s\n",
                       hbm_node, strerror(errno));
    }

    if (safe_memset_hugepage(ptr, aligned_size) != 0) {
        fengwu_eprintf("ERROR: hugepage first-touch SIGBUS on node %d "
                       "(physical pages exhausted under concurrent allocation)\n",
                       hbm_node);
        munmap(ptr, aligned_size);
        return NULL;
    }

    fengwu_printf("[MEMPOOL-HBM] Allocated via MAP_HUGETLB: %.2f GB on node %d\n",
                  (double)aligned_size / (1024.0*1024.0*1024.0), hbm_node);
    return ptr;
}

static void free_hugepage(void* ptr, size_t size) {
    if (ptr && ptr != MAP_FAILED) {
        size_t aligned_size = align_up(size, FENGWU_HUGEPAGE_SIZE);
        munmap(ptr, aligned_size);
    }
}
#endif /* ARCH_920F */

/* ------------------------------------------------------------------ */
/*  DDR 池公开接口                                                      */
/* ------------------------------------------------------------------ */
int fengwu_mem_init(size_t pool_size_bytes, int numa_node) {
    if (g_pool.initialized) {
        fengwu_mem_destroy();
    }

    size_t size = pool_size_bytes;
    if (size == 0) {
        const char* env = getenv("FENGWU_MEM_SIZE_GB");
        size = env ? (size_t)(atof(env) * 1024 * 1024 * 1024) : FENGWU_MEM_DEFAULT_SIZE;
    }
    size_t alloc_size = size + FENGWU_MEM_ALIGN;

    void* base = NULL;
    g_pool.numa_node = numa_node;
    g_pool.alloc_type = POOL_ALLOC_NUMA;

#if defined(USE_ONEDNN)
    if (numa_node >= 0) {
        base = numa_alloc_onnode(alloc_size, numa_node);
    } else {
        base = malloc(alloc_size);
    }
#else
    {
        void* aligned = NULL;
        int ret = posix_memalign(&aligned, FENGWU_MEM_ALIGN, alloc_size);
        if (ret == 0) base = aligned;
    }
#endif

    if (!base) {
        fengwu_eprintf("ERROR: fengwu_mem_init failed to allocate %.2f GB DDR pool\n",
                       (double)size / (1024.0*1024.0*1024.0));
        return -1;
    }

    uintptr_t raw     = (uintptr_t)base;
    uintptr_t aligned = (raw + FENGWU_MEM_ALIGN - 1) & ~((uintptr_t)FENGWU_MEM_ALIGN - 1);

    g_pool.base         = base;
    g_pool.aligned_base = (char*)aligned;
    g_pool.total_size   = size;
    g_pool.initialized  = 1;
    pool_init_freelist(&g_pool);

    fengwu_printf("[MEMPOOL-DDR] Initialized: %.2f GB at %p (NUMA node %d)\n",
                  (double)size / (1024.0*1024.0*1024.0), (void*)aligned, numa_node);
    return 0;
}

void* fengwu_malloc(size_t size) {
    void* result = pool_malloc(&g_pool, size);
    if (!result && g_pool.initialized) {
        fengwu_eprintf("ERROR: fengwu_malloc: DDR pool exhausted "
                       "(used %.2f GB / %.2f GB, requested %zu bytes)\n",
                       (double)g_pool.used_size / (1024.0*1024.0*1024.0),
                       (double)g_pool.total_size / (1024.0*1024.0*1024.0), size);
    }
    if (!result) result = malloc(size);  /* fallback */
    return result;
}

void* fengwu_calloc(size_t count, size_t elem_size) {
    size_t total = count * elem_size;
    void* ptr = fengwu_malloc(total);
    if (ptr) memset(ptr, 0, total);
    return ptr;
}

void fengwu_free(void* ptr) {
    if (!ptr) return;

    /* 先判断属于哪个池 */
    if (g_hbm_pool.initialized &&
        (char*)ptr >= g_hbm_pool.aligned_base &&
        (char*)ptr <  g_hbm_pool.aligned_base + g_hbm_pool.total_size) {
        pool_free(&g_hbm_pool, ptr);
        return;
    }
    if (g_pool.initialized &&
        (char*)ptr >= g_pool.aligned_base &&
        (char*)ptr <  g_pool.aligned_base + g_pool.total_size) {
        pool_free(&g_pool, ptr);
        return;
    }
    /* 不在任何池内，走系统 free */
    free(ptr);
}

void fengwu_free_sized(void* ptr, size_t size) {
    (void)size;
    fengwu_free(ptr);
}

void fengwu_mem_destroy(void) {
    if (!g_pool.initialized) return;

    fengwu_printf("[MEMPOOL-DDR] Destroying: used %.2f / %.2f GB  "
                  "allocs=%zu frees=%zu coalesces=%zu\n",
                  (double)g_pool.used_size  / (1024.0*1024.0*1024.0),
                  (double)g_pool.total_size / (1024.0*1024.0*1024.0),
                  g_pool.alloc_count, g_pool.free_count, g_pool.coalesce_count);

#if defined(USE_ONEDNN)
    if (g_pool.numa_node >= 0)
        numa_free(g_pool.base, g_pool.total_size + FENGWU_MEM_ALIGN);
    else
        free(g_pool.base);
#else
    free(g_pool.base);
#endif
    memset(&g_pool, 0, sizeof(g_pool));
}

size_t fengwu_mem_get_used(void)  { return g_pool.used_size;  }
size_t fengwu_mem_get_total(void) { return g_pool.total_size; }

/* ------------------------------------------------------------------ */
/*  HBM 池公开接口                                                      */
/* ------------------------------------------------------------------ */
int fengwu_hbm_init(size_t hbm_size_bytes, int ddr_numa_node) {
#if !defined(ARCH_920F)
    (void)hbm_size_bytes; (void)ddr_numa_node;
    fengwu_printf("[MEMPOOL-HBM] Not supported on this platform\n");
    return -1;
#else
    if (g_hbm_pool.initialized) {
        fengwu_hbm_destroy();
    }

    size_t size = hbm_size_bytes;
    if (size == 0) {
        const char* env = getenv("FENGWU_HBM_SIZE_GB");
        size = env ? (size_t)(atof(env) * 1024 * 1024 * 1024) : FENGWU_HBM_DEFAULT_SIZE;
    }
    /* 对齐到 2MB hugepage */
    size = align_up(size, FENGWU_HUGEPAGE_SIZE);

    int hbm_node = ddr_numa_node + HBM_NODE_OFFSET;

    /* 读取该节点实际空闲 hugepage 数，避免与 KML_BLAS_USE_HBM 等抢占冲突
     * KML_BLAS_USE_HBM 经验值需要 1840 个 2MB 大页（约3.6GB），固定预留
     * 取 min(请求量, (空闲量 - KML_RESERVED_PAGES) 向下对齐) */
    size_t free_pages = read_free_hugepages(hbm_node);
    if (free_pages > 0) {
        const size_t KML_RESERVED_PAGES = 16;  /* 系统小余量 */
        size_t our_pages = (free_pages > KML_RESERVED_PAGES)
                           ? (free_pages - KML_RESERVED_PAGES) : 0;
        size_t available = our_pages * FENGWU_HUGEPAGE_SIZE;
        if (size > available) {
            fengwu_printf("[MEMPOOL-HBM] Requested %.2f GB but only %.2f GB available "
                          "(node %d free_pages=%zu, reserving %zu pages for KML)\n",
                          (double)size / (1024.0*1024.0*1024.0),
                          (double)available / (1024.0*1024.0*1024.0),
                          hbm_node, free_pages, KML_RESERVED_PAGES);
            size = align_up(available, FENGWU_HUGEPAGE_SIZE);
        }
    } else {
        fengwu_printf("[MEMPOOL-HBM] WARNING: cannot read free_hugepages for node %d, "
                      "proceeding with requested size\n", hbm_node);
    }

    if (size < FENGWU_HUGEPAGE_SIZE) {
        fengwu_eprintf("[MEMPOOL-HBM] Not enough free hugepages on node %d, HBM disabled\n",
                       hbm_node);
        return -1;
    }

    fengwu_printf("[MEMPOOL-HBM] Allocating %.2f GB on HBM node %d (DDR node %d + %d)...\n",
                  (double)size / (1024.0*1024.0*1024.0), hbm_node, ddr_numa_node, HBM_NODE_OFFSET);

    /* mmap MAP_HUGETLB 的 reservation 是全局竞争的（per-hstate），
     * 多进程并发时即使各自节点有空闲页，全局 free-resv 可能不够。
     * 策略：失败时缩小请求量重试，每次减半，直到成功或低于最小阈值。 */
    void* base = NULL;
    size_t try_size = size;
    const size_t min_useful_size = (size_t)512ULL * 1024 * 1024;  /* 最小512MB才有意义 */
    while (try_size >= min_useful_size) {
        base = alloc_hugepage_on_node(try_size, hbm_node);
        if (base) break;
        /* 缩小到当前的一半，对齐到 hugepage */
        try_size = align_up(try_size / 2, FENGWU_HUGEPAGE_SIZE);
        fengwu_printf("[MEMPOOL-HBM] Retrying with %.2f GB...\n",
                      (double)try_size / (1024.0*1024.0*1024.0));
    }
    size = try_size;  /* 更新为实际分配的大小 */
    if (!base) {
        fengwu_eprintf("[MEMPOOL-HBM] WARNING: HBM pool init failed, HBM acceleration disabled\n");
        return -1;
    }

    g_hbm_pool.base         = base;
    g_hbm_pool.aligned_base = (char*)base;  /* mmap返回已对齐 */
    g_hbm_pool.total_size   = size;
    g_hbm_pool.numa_node    = hbm_node;
    g_hbm_pool.alloc_type   = POOL_ALLOC_HUGEPAGE;
    g_hbm_pool.initialized  = 1;
    pool_init_freelist(&g_hbm_pool);

    fengwu_printf("[MEMPOOL-HBM] Initialized: %.2f GB at %p (HBM node %d)\n",
                  (double)size / (1024.0*1024.0*1024.0), base, hbm_node);
    return 0;
#endif
}

void* fengwu_malloc_hbm(size_t size) {
    if (!g_hbm_pool.initialized) {
        /* HBM池未初始化，fallback到DDR */
        return fengwu_malloc(size);
    }
    void* result = pool_malloc(&g_hbm_pool, size);
    if (!result) {
        fengwu_eprintf("WARNING: fengwu_malloc_hbm: HBM pool exhausted "
                       "(used %.2f GB / %.2f GB, requested %zu bytes), fallback to DDR\n",
                       (double)g_hbm_pool.used_size  / (1024.0*1024.0*1024.0),
                       (double)g_hbm_pool.total_size / (1024.0*1024.0*1024.0), size);
        result = fengwu_malloc(size);  /* fallback DDR */
    }
    return result;
}

void* fengwu_calloc_hbm(size_t count, size_t elem_size) {
    size_t total = count * elem_size;
    void* ptr = fengwu_malloc_hbm(total);
    if (ptr) memset(ptr, 0, total);
    return ptr;
}

int fengwu_hbm_available(void) {
    return g_hbm_pool.initialized;
}

void fengwu_hbm_destroy(void) {
#if defined(ARCH_920F)
    if (!g_hbm_pool.initialized) return;

    fengwu_printf("[MEMPOOL-HBM] Destroying: used %.2f / %.2f GB  "
                  "allocs=%zu frees=%zu coalesces=%zu\n",
                  (double)g_hbm_pool.used_size  / (1024.0*1024.0*1024.0),
                  (double)g_hbm_pool.total_size / (1024.0*1024.0*1024.0),
                  g_hbm_pool.alloc_count, g_hbm_pool.free_count, g_hbm_pool.coalesce_count);

    free_hugepage(g_hbm_pool.base, g_hbm_pool.total_size);
    memset(&g_hbm_pool, 0, sizeof(g_hbm_pool));
#endif
}

size_t fengwu_hbm_get_used(void)  { return g_hbm_pool.used_size;  }
size_t fengwu_hbm_get_total(void) { return g_hbm_pool.total_size; }