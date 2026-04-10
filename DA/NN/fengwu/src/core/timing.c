/**
 * 时间统计模块实现
 */

#include "timing.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "fengwu_log.h"

// 全局时间统计数组
TimingStats g_timing_stats[MAX_TIMING_ENTRIES];
int g_timing_count = 0;
int g_timing_enabled = 1;

// 初始化时间统计系统
void timing_init(void) {
    memset(g_timing_stats, 0, sizeof(g_timing_stats));
    g_timing_count = 0;
    const char* env = getenv("FENGWU_TIMING");
    g_timing_enabled = (env && strcmp(env, "0") == 0) ? 0 : 1;
}

// 查找或创建统计条目
static TimingStats* timing_find_or_create(const char* name) {
    // 查找现有条目
    for (int i = 0; i < g_timing_count; i++) {
        if (strcmp(g_timing_stats[i].name, name) == 0) {
            return &g_timing_stats[i];
        }
    }
    
    // 创建新条目
    if (g_timing_count >= MAX_TIMING_ENTRIES) {
        fengwu_eprintf( "WARNING: Timing stats array full, cannot add '%s'\n", name);
        return NULL;
    }
    
    TimingStats* stats = &g_timing_stats[g_timing_count];
    strncpy(stats->name, name, sizeof(stats->name) - 1);
    stats->name[sizeof(stats->name) - 1] = '\0';
    stats->total_time = 0.0;
    stats->call_count = 0;
    stats->min_time = 1e10;
    stats->max_time = 0.0;
    g_timing_count++;
    
    return stats;
}

// 开始计时
double timing_start(const char* name) {
    if (!g_timing_enabled) {
        return 0.0;
    }
    return omp_get_wtime();
}

// 结束计时并记录
void timing_end(const char* name, double start_time) {
    if (!g_timing_enabled || start_time == 0.0) {
        return;
    }
    
    double elapsed = omp_get_wtime() - start_time;
    
    // 使用临界区保护共享数据
    #pragma omp critical
    {
        TimingStats* stats = timing_find_or_create(name);
        if (stats) {
            stats->total_time += elapsed;
            stats->call_count++;
            if (elapsed < stats->min_time) {
                stats->min_time = elapsed;
            }
            if (elapsed > stats->max_time) {
                stats->max_time = elapsed;
            }
        }
    }
}

// 打印所有统计信息
void timing_print_all(void) {
    if (!g_timing_enabled || g_timing_count == 0) {
        return;
    }
    
    fengwu_printf("\n");
    fengwu_printf("================================================================================\n");
    fengwu_printf("TIMING STATISTICS\n");
    fengwu_printf("================================================================================\n");
    fengwu_printf("%-60s %12s %10s %12s %12s %12s\n", 
           "Function/Module", "Calls", "Total(s)", "Avg(s)", "Min(s)", "Max(s)");
    fengwu_printf("--------------------------------------------------------------------------------\n");
    
    // 按总耗时排序
    TimingStats sorted[MAX_TIMING_ENTRIES];
    memcpy(sorted, g_timing_stats, sizeof(g_timing_stats));
    
    // 简单冒泡排序（按总耗时降序）
    for (int i = 0; i < g_timing_count - 1; i++) {
        for (int j = 0; j < g_timing_count - i - 1; j++) {
            if (sorted[j].total_time < sorted[j + 1].total_time) {
                TimingStats temp = sorted[j];
                sorted[j] = sorted[j + 1];
                sorted[j + 1] = temp;
            }
        }
    }
    
    // 打印统计信息
    for (int i = 0; i < g_timing_count; i++) {
        TimingStats* stats = &sorted[i];
        double avg_time = stats->call_count > 0 ? stats->total_time / stats->call_count : 0.0;
        fengwu_printf("%-60s %12ld %12.6f %12.6f %12.6f %12.6f\n",
               stats->name,
               (long)stats->call_count,
               stats->total_time,
               avg_time,
               stats->min_time,
               stats->max_time);
    }
    
    fengwu_printf("================================================================================\n");
    fengwu_printf("\n");
}

// 打印统计信息到文件
void timing_print_to_file(const char* filename) {
    if (!g_timing_enabled || g_timing_count == 0) {
        return;
    }
    
    FILE* fp = fopen(filename, "w");
    if (!fp) {
        fengwu_eprintf( "ERROR: Failed to open file for writing timing stats: %s\n", filename);
        return;
    }
    
    fprintf(fp, "================================================================================\n");
    fprintf(fp, "TIMING STATISTICS\n");
    fprintf(fp, "================================================================================\n");
    fprintf(fp, "%-60s %12s %10s %12s %12s %12s\n", 
           "Function/Module", "Calls", "Total(s)", "Avg(s)", "Min(s)", "Max(s)");
    fprintf(fp, "--------------------------------------------------------------------------------\n");
    
    // 按总耗时排序
    TimingStats sorted[MAX_TIMING_ENTRIES];
    memcpy(sorted, g_timing_stats, sizeof(g_timing_stats));
    
    // 简单冒泡排序（按总耗时降序）
    for (int i = 0; i < g_timing_count - 1; i++) {
        for (int j = 0; j < g_timing_count - i - 1; j++) {
            if (sorted[j].total_time < sorted[j + 1].total_time) {
                TimingStats temp = sorted[j];
                sorted[j] = sorted[j + 1];
                sorted[j + 1] = temp;
            }
        }
    }
    
    // 打印统计信息
    for (int i = 0; i < g_timing_count; i++) {
        TimingStats* stats = &sorted[i];
        double avg_time = stats->call_count > 0 ? stats->total_time / stats->call_count : 0.0;
        fprintf(fp, "%-60s %12ld %12.6f %12.6f %12.6f %12.6f\n",
               stats->name,
               (long)stats->call_count,
               stats->total_time,
               avg_time,
               stats->min_time,
               stats->max_time);
    }
    
    fprintf(fp, "================================================================================\n");
    
    fclose(fp);
    fengwu_printf("[INFO] Timing statistics saved to: %s\n", filename);
}

// 清理时间统计系统（仅重置，不打印；由调用方在需要时先调用 timing_print_all）
void timing_cleanup(void) {
    memset(g_timing_stats, 0, sizeof(g_timing_stats));
    g_timing_count = 0;
}
