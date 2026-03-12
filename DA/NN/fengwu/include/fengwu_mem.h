/**
 * FengWu 内存池模块
 * 
 * 在 fengwu_init 时预分配一大块内存（默认16GB），
 * 所有后续的 malloc/calloc/numa_alloc_onnode 都从池中分配，
 * fengwu_finalize 时一次性释放整个池。
 *
 * 采用 Best-Fit Free List 策略：
 * - 支持真正的内存回收和重用
 * - Best-Fit 查找减少内存碎片
 * - 相邻空闲块自动合并
 * - fengwu_free 会真正释放内存供后续分配使用
 */

#ifndef FENGWU_MEM_H
#define FENGWU_MEM_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * 初始化内存池
 * @param pool_size_bytes 池大小（字节），传0则使用默认值 16GB
 * @param numa_node       NUMA节点ID，-1表示不绑定NUMA
 * @return 0 成功，非0 失败
 */
int fengwu_mem_init(size_t pool_size_bytes, int numa_node);

/**
 * 从内存池分配内存（替代 malloc / numa_alloc_onnode）
 * 返回的指针按64字节对齐，满足NUMA和申威从核DMA要求
 * @param size 请求字节数
 * @return 指向分配内存的指针，失败返回 NULL
 */
void* fengwu_malloc(size_t size);

/**
 * 从内存池分配并清零（替代 calloc）
 * @param count 元素个数
 * @param elem_size 每个元素字节数
 * @return 指向分配内存的指针，失败返回 NULL
 */
void* fengwu_calloc(size_t count, size_t elem_size);

/**
 * 释放内存（真正回收，可供后续分配重用）
 * 自动合并相邻空闲块减少碎片
 */
void fengwu_free(void* ptr);

/**
 * 释放内存（带大小参数，兼容 numa_free 签名）
 */
void fengwu_free_sized(void* ptr, size_t size);

/**
 * 销毁内存池，释放所有预分配内存
 */
void fengwu_mem_destroy(void);

/**
 * 查询内存池使用情况
 */
size_t fengwu_mem_get_used(void);
size_t fengwu_mem_get_total(void);

#ifdef __cplusplus
}
#endif

#endif /* FENGWU_MEM_H */
