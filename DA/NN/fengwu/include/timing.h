/**
 * 时间统计模块
 * 用于统计每个模块和函数的耗时，帮助定位性能瓶颈
 */

#ifndef TIMING_H
#define TIMING_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <omp.h>

#ifdef __cplusplus
extern "C" {
#endif

// 时间统计结构体
typedef struct {
    char name[256];           // 函数/模块名称
    double total_time;         // 总耗时（秒）
    int64_t call_count;        // 调用次数
    double min_time;          // 最小耗时
    double max_time;          // 最大耗时
} TimingStats;

// 全局时间统计数组
#define MAX_TIMING_ENTRIES 1000
extern TimingStats g_timing_stats[MAX_TIMING_ENTRIES];
extern int g_timing_count;
extern int g_timing_enabled;

// 初始化时间统计系统
void timing_init(void);

// 开始计时
double timing_start(const char* name);

// 结束计时并记录
void timing_end(const char* name, double start_time);

// 打印所有统计信息
void timing_print_all(void);

// 打印统计信息到文件
void timing_print_to_file(const char* filename);

// 清理时间统计系统
void timing_cleanup(void);

// 每包含本头的 .c 文件拥有一个静态变量，避免同一函数内多处 TIMING_START 重定义
static double _timing_t0 __attribute__((unused));

// 宏定义：自动计时（函数入口和出口）；name 可为字符串字面量；不可嵌套多对
#define TIMING_START(name) \
    (_timing_t0 = timing_start(name))

#define TIMING_END(name) \
    timing_end(name, _timing_t0)

// 宏定义：函数级别的自动计时
#define TIMING_FUNC_START() \
    double _timing_func_start = timing_start(__FUNCTION__)

#define TIMING_FUNC_END() \
    timing_end(__FUNCTION__, _timing_func_start)

// 宏定义：带模块名称的函数计时
#define TIMING_FUNC_START_MODULE(module) \
    char _timing_func_name[512]; \
    snprintf(_timing_func_name, sizeof(_timing_func_name), "%s::%s", module, __FUNCTION__); \
    double _timing_func_start = timing_start(_timing_func_name)

#define TIMING_FUNC_END_MODULE(module) \
    char _timing_func_name[512]; \
    snprintf(_timing_func_name, sizeof(_timing_func_name), "%s::%s", module, __FUNCTION__); \
    timing_end(_timing_func_name, _timing_func_start)

#ifdef __cplusplus
}
#endif

#endif // TIMING_H
