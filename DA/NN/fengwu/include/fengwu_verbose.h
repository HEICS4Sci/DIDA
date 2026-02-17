/**
 * FengWu 统一控制打印信息
 * 编译时定义 FENGWU_VERBOSE（如 CMake -DFENGWU_VERBOSE=ON 或 -DFENGWU_VERBOSE）时，
 * FENGWU_LOG 输出到 stdout；未定义时不产生任何输出。
 * ERROR/WARNING 类 fprintf(stderr,...) 不受此控制，始终输出。
 */
#ifndef FENGWU_VERBOSE_H
#define FENGWU_VERBOSE_H

#include <stdio.h>

#ifdef FENGWU_VERBOSE
# define FENGWU_LOG(fmt, ...) printf(fmt, ##__VA_ARGS__)
#else
# define FENGWU_LOG(fmt, ...) ((void)0)
#endif

#endif /* FENGWU_VERBOSE_H */
