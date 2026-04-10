#ifndef FENGWU_LOG_H
#define FENGWU_LOG_H

#include <stdio.h>

/**
 * 统一可控打印
 * - 定义 FENGWU_VERBOSE 为 0 可关闭所有 fengwu_printf / fengwu_eprintf 输出（编译期）
 * - 默认未定义时视为 1，即默认打印
 */
#ifndef FENGWU_VERBOSE
#define FENGWU_VERBOSE 1
#endif

#if FENGWU_VERBOSE
#  define fengwu_printf(...)    printf(__VA_ARGS__)
#  define fengwu_eprintf(...)   fprintf(stderr, __VA_ARGS__)
#else
#  define fengwu_printf(...)    ((void)0)
#  define fengwu_eprintf(...)   ((void)0)
#endif

#endif /* FENGWU_LOG_H */
