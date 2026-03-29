/**
 * DIDA HBM 大页内存池（bump 分配），由环境变量 DIDA_HBM_SIZE_GB 控制总大小。
 * 逻辑与仓库根目录 bench_hbm_mem.c 一致；不足则分配失败并写 stderr。
 */
#ifndef DIDA_HBM_POOL_H
#define DIDA_HBM_POOL_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/** init_from_env：0=池已就绪；1=未设置或无效 env，池未启用（非致命）；-1=mmap 失败 */
int dida_hbm_pool_init_from_env(void);
int dida_hbm_pool_active(void);
void dida_hbm_pool_reset(void);
void dida_hbm_pool_destroy(void);

/**
 * 在池内分配 nbytes，按 align 对齐（align==0 视为 64）。
 * 成功返回指针；池未启用、空间不足或溢出返回 NULL 并打印错误信息。
 */
void *dida_hbm_pool_alloc(size_t nbytes, size_t align);

void dida_hbm_pool_get_stats(size_t *used_out, size_t *capacity_out, size_t *peak_used_out,
                             size_t *n_allocs_out);

#ifdef __cplusplus
}
#endif

#endif /* DIDA_HBM_POOL_H */
