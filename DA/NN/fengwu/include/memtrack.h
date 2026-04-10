/**
 * 内存追踪模块
 * 追踪 tensor 分配/释放，统计当前占用、峰值、各阶段峰值
 *
 * 用法：
 *   memtrack_init();
 *   memtrack_alloc(byte_size);          // 在 tensor_create 成功后调用
 *   memtrack_free(byte_size);           // 在 tensor_destroy 释放 data 后调用
 *   memtrack_stage_begin("encoder");    // 标记阶段开始
 *   memtrack_stage_end("encoder");      // 标记阶段结束，记录该阶段峰值
 *   memtrack_print_report();            // 打印汇总
 *   memtrack_cleanup();
 */

#ifndef FENGWU_MEMTRACK_H
#define FENGWU_MEMTRACK_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

void memtrack_init(void);
void memtrack_alloc(size_t bytes);
void memtrack_free(size_t bytes);
void memtrack_stage_begin(const char* stage_name);
void memtrack_stage_end(const char* stage_name);
void memtrack_print_report(void);
void memtrack_cleanup(void);

/* 查询接口 */
size_t memtrack_get_current(void);
size_t memtrack_get_peak(void);

#ifdef __cplusplus
}
#endif

#endif /* FENGWU_MEMTRACK_H */
