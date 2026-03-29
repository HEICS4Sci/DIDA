/**
 * 内存追踪模块实现
 * 线程安全（使用 omp critical），轻量级开销
 */

#include "memtrack.h"
#include "fengwu_log.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* ---- 阶段记录 ---- */
#define MAX_STAGES 64

typedef struct {
    char name[128];
    size_t mem_at_begin;     /* 阶段开始时的 current */
    size_t peak_during;      /* 阶段期间的峰值 */
    size_t alloc_count;      /* 阶段内分配次数 */
    size_t free_count;       /* 阶段内释放次数 */
    size_t alloc_bytes;      /* 阶段内分配总字节 */
    size_t free_bytes;       /* 阶段内释放总字节 */
} StageRecord;

/* ---- 全局状态 ---- */
static size_t g_current_bytes  = 0;
static size_t g_peak_bytes     = 0;
static size_t g_total_allocs   = 0;
static size_t g_total_frees    = 0;
static size_t g_total_alloc_bytes = 0;
static size_t g_total_free_bytes  = 0;

static StageRecord g_stages[MAX_STAGES];
static int g_stage_count = 0;

/* 当前活跃阶段索引，-1 表示无 */
static int g_active_stage = -1;

static int g_initialized = 0;

/* ---- 辅助：格式化字节 ---- */
static void fmt_bytes(size_t bytes, char* buf, size_t buflen) {
    if (bytes >= (size_t)1024 * 1024 * 1024) {
        snprintf(buf, buflen, "%.2f GB", (double)bytes / (1024.0 * 1024.0 * 1024.0));
    } else if (bytes >= (size_t)1024 * 1024) {
        snprintf(buf, buflen, "%.2f MB", (double)bytes / (1024.0 * 1024.0));
    } else if (bytes >= 1024) {
        snprintf(buf, buflen, "%.2f KB", (double)bytes / 1024.0);
    } else {
        snprintf(buf, buflen, "%zu B", bytes);
    }
}

/* ---- 公开接口 ---- */

void memtrack_init(void) {
    g_current_bytes = 0;
    g_peak_bytes = 0;
    g_total_allocs = 0;
    g_total_frees = 0;
    g_total_alloc_bytes = 0;
    g_total_free_bytes = 0;
    g_stage_count = 0;
    g_active_stage = -1;
    const char* env = getenv("FENGWU_MEMTRACK");
    g_initialized = (env && strcmp(env, "0") == 0) ? 0 : 1;
}

void memtrack_alloc(size_t bytes) {
    if (!g_initialized) return;
#ifdef _OPENMP
    #pragma omp critical(memtrack)
#endif
    {
        g_current_bytes += bytes;
        g_total_allocs++;
        g_total_alloc_bytes += bytes;
        if (g_current_bytes > g_peak_bytes) {
            g_peak_bytes = g_current_bytes;
        }
        /* 更新活跃阶段 */
        if (g_active_stage >= 0) {
            StageRecord* s = &g_stages[g_active_stage];
            s->alloc_count++;
            s->alloc_bytes += bytes;
            if (g_current_bytes > s->peak_during) {
                s->peak_during = g_current_bytes;
            }
        }
    }
}

void memtrack_free(size_t bytes) {
    if (!g_initialized) return;
#ifdef _OPENMP
    #pragma omp critical(memtrack)
#endif
    {
        if (bytes > g_current_bytes) {
            fengwu_eprintf("[MEMTRACK] WARNING: free %zu bytes but only %zu tracked, resetting to 0\n",
                    bytes, g_current_bytes);
            g_current_bytes = 0;
        } else {
            g_current_bytes -= bytes;
        }
        g_total_frees++;
        g_total_free_bytes += bytes;
        /* 更新活跃阶段 */
        if (g_active_stage >= 0) {
            g_stages[g_active_stage].free_count++;
            g_stages[g_active_stage].free_bytes += bytes;
        }
    }
}

void memtrack_stage_begin(const char* stage_name) {
    if (!g_initialized) return;
#ifdef _OPENMP
    #pragma omp critical(memtrack)
#endif
    {
        if (g_stage_count < MAX_STAGES) {
            StageRecord* s = &g_stages[g_stage_count];
            strncpy(s->name, stage_name, sizeof(s->name) - 1);
            s->name[sizeof(s->name) - 1] = '\0';
            s->mem_at_begin = g_current_bytes;
            s->peak_during = g_current_bytes;
            s->alloc_count = 0;
            s->free_count = 0;
            s->alloc_bytes = 0;
            s->free_bytes = 0;
            g_active_stage = g_stage_count;
            g_stage_count++;
        }
    }
}

void memtrack_stage_end(const char* stage_name) {
    if (!g_initialized) return;
#ifdef _OPENMP
    #pragma omp critical(memtrack)
#endif
    {
        /* 找到匹配的阶段（通常就是 active） */
        if (g_active_stage >= 0 &&
            strcmp(g_stages[g_active_stage].name, stage_name) == 0) {
            g_active_stage = -1;  /* 退出阶段 */
        }
    }
}

size_t memtrack_get_current(void) {
    return g_current_bytes;
}

size_t memtrack_get_peak(void) {
    return g_peak_bytes;
}

void memtrack_print_report(void) {
    if (!g_initialized) return;

    char buf1[64], buf2[64], buf3[64], buf4[64], buf5[64];

    fengwu_printf("\n");
    fengwu_printf("╔══════════════════════════════════════════════════════════════════════╗\n");
    fengwu_printf("║                    MEMORY TRACKING REPORT                           ║\n");
    fengwu_printf("╠══════════════════════════════════════════════════════════════════════╣\n");

    fmt_bytes(g_peak_bytes, buf1, sizeof(buf1));
    fmt_bytes(g_current_bytes, buf2, sizeof(buf2));
    fmt_bytes(g_total_alloc_bytes, buf3, sizeof(buf3));
    fmt_bytes(g_total_free_bytes, buf4, sizeof(buf4));

    fengwu_printf("║  Global Peak Memory:    %-20s                     ║\n", buf1);
    fengwu_printf("║  Current Memory:        %-20s                     ║\n", buf2);
    fengwu_printf("║  Total Allocations:     %-10zu  (%-20s)       ║\n", g_total_allocs, buf3);
    fengwu_printf("║  Total Frees:           %-10zu  (%-20s)       ║\n", g_total_frees, buf4);

    if (g_total_allocs > 0) {
        size_t avg = g_total_alloc_bytes / g_total_allocs;
        fmt_bytes(avg, buf5, sizeof(buf5));
        fengwu_printf("║  Avg Alloc Size:        %-20s                     ║\n", buf5);
    }

    /* 峰值利用率 = peak / total_alloc_bytes，反映 buffer 复用程度 */
    if (g_total_alloc_bytes > 0) {
        double reuse_ratio = (double)g_total_alloc_bytes / (double)g_peak_bytes;
        fengwu_printf("║  Alloc/Peak Ratio:      %-8.2fx  (lower=better reuse)            ║\n", reuse_ratio);
    }

    if (g_stage_count > 0) {
        fengwu_printf("╠══════════════════════════════════════════════════════════════════════╣\n");
        fengwu_printf("║  Stage Details:                                                     ║\n");
        fengwu_printf("╠══════════════════════════════════════════════════════════════════════╣\n");
        fengwu_printf("║  %-24s %10s %10s %8s %8s    ║\n",
               "Stage", "Peak", "NetDelta", "Allocs", "Frees");
        fengwu_printf("║  %-24s %10s %10s %8s %8s    ║\n",
               "------------------------", "----------", "----------", "--------", "--------");

        for (int i = 0; i < g_stage_count; i++) {
            StageRecord* s = &g_stages[i];
            fmt_bytes(s->peak_during, buf1, sizeof(buf1));

            int64_t net_delta = (int64_t)s->alloc_bytes - (int64_t)s->free_bytes;
            char delta_buf[64];
            if (net_delta >= 0) {
                fmt_bytes((size_t)net_delta, buf2, sizeof(buf2));
                snprintf(delta_buf, sizeof(delta_buf), "+%s", buf2);
            } else {
                fmt_bytes((size_t)(-net_delta), buf2, sizeof(buf2));
                snprintf(delta_buf, sizeof(delta_buf), "-%s", buf2);
            }

            fengwu_printf("║  %-24s %10s %10s %8zu %8zu    ║\n",
                   s->name, buf1, delta_buf, s->alloc_count, s->free_count);
        }
    }

    fengwu_printf("╚══════════════════════════════════════════════════════════════════════╝\n");
    fengwu_printf("\n");
#if FENGWU_VERBOSE
    fflush(stdout);
#endif
}

void memtrack_cleanup(void) {
    g_initialized = 0;
}
