/**
 * FengWu 内存池模块 - 双池设计
 *
 * DDR池：普通 NUMA 分配，存放模型权重等冷数据
 * HBM池：mmap(MAP_HUGETLB) + mbind(MPOL_BIND) 分配，存放激活值等热数据
 *        HBM节点 = DDR节点 + 16（深超二期C2平台）
 *
 * 两个池共用 Best-Fit Free List 分配策略：
 * - 支持真正的内存回收和重用
 * - Best-Fit 查找减少内存碎片
 * - 相邻空闲块自动合并
 * - fengwu_free 自动判断指针属于哪个池
 */

#ifndef FENGWU_MEM_H
#define FENGWU_MEM_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/*  DDR 池接口                                                          */
/* ------------------------------------------------------------------ */

/** 初始化DDR内存池，pool_size_bytes=0 使用默认8GB，numa_node=-1不绑定 */
int    fengwu_mem_init(size_t pool_size_bytes, int numa_node);

/** 从DDR池分配（64字节对齐），池满时fallback到系统malloc */
void*  fengwu_malloc(size_t size);

/** 从DDR池分配并清零 */
void*  fengwu_calloc(size_t count, size_t elem_size);

/** 释放内存，自动判断属于DDR池/HBM池/系统堆 */
void   fengwu_free(void* ptr);

/** 带大小参数的释放（兼容 numa_free 签名） */
void   fengwu_free_sized(void* ptr, size_t size);

/** 销毁DDR池 */
void   fengwu_mem_destroy(void);

size_t fengwu_mem_get_used(void);
size_t fengwu_mem_get_total(void);

/* ------------------------------------------------------------------ */
/*  HBM 池接口（仅 USE_ONEDNN 平台有效）                               */
/* ------------------------------------------------------------------ */

/**
 * 初始化HBM池
 * @param hbm_size_bytes  池大小，0则使用默认2GB（或环境变量FENGWU_HBM_SIZE_GB）
 * @param ddr_numa_node   当前DDR NUMA节点，HBM节点自动设为 ddr_numa_node+16
 * @return 0成功，-1失败（失败时HBM加速自动禁用，不影响程序运行）
 */
int    fengwu_hbm_init(size_t hbm_size_bytes, int ddr_numa_node);

/** 从HBM池分配热数据，HBM池满或未初始化时自动fallback到DDR */
void*  fengwu_malloc_hbm(size_t size);

/** 从HBM池分配并清零 */
void*  fengwu_calloc_hbm(size_t count, size_t elem_size);

/** HBM池是否可用 */
int    fengwu_hbm_available(void);

/** 销毁HBM池（munmap释放hugepages） */
void   fengwu_hbm_destroy(void);

size_t fengwu_hbm_get_used(void);
size_t fengwu_hbm_get_total(void);

#ifdef __cplusplus
}
#endif

#endif /* FENGWU_MEM_H */
