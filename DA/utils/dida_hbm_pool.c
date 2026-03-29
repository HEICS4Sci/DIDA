/**
 * HBM 大页内存池：DIDA_HBM_SIZE_GB + bump 分配（与 bench_hbm_mem.c 同逻辑）
 */
#define _GNU_SOURCE
#include "dida_hbm_pool.h"

#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>

#if !defined(DIDA_HBM_POOL_DISABLED)

#include <numa.h>
#include <numaif.h>

#ifndef MAP_HUGE_SHIFT
#define MAP_HUGE_SHIFT 26
#endif
#ifndef MAP_HUGE_MASK
#define MAP_HUGE_MASK 0x3f
#endif
#ifndef MAP_HUGE_2MB
#define MAP_HUGE_2MB (21 << MAP_HUGE_SHIFT)
#endif

#define HBM_NODE 2
#define HBM_FALLBACK_NODE 0

static int g_numa_ok = -1;

static int ensure_numa(void) {
  if (g_numa_ok >= 0) return g_numa_ok;
  if (numa_available() < 0) {
    g_numa_ok = 0;
    return 0;
  }
  g_numa_ok = 1;
  return 1;
}

static size_t align_up(size_t x, size_t a) {
  if (a == 0) return x;
  return (x + a - 1u) & ~(a - 1u);
}

static void *map_hbm_hugepage_region(size_t nbytes, int *err_out) {
  if (err_out) *err_out = 0;
  if (nbytes == 0) return NULL;

  size_t page_size = 2u * 1024u * 1024u;
  size_t aligned_size = (nbytes + page_size - 1u) & ~(page_size - 1u);

  if (aligned_size < nbytes || aligned_size == 0) {
    if (err_out) *err_out = EINVAL;
    return NULL;
  }

  void *ptr = mmap(NULL, aligned_size, PROT_READ | PROT_WRITE,
                   MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB | MAP_HUGE_2MB, -1, 0);
  if (ptr == MAP_FAILED) {
    if (err_out) *err_out = errno;
    return NULL;
  }

  if (ensure_numa()) {
    unsigned long nodemask = 0;
    int node = HBM_NODE;
    if (numa_node_size64(node, NULL) <= 0) node = HBM_FALLBACK_NODE;
    nodemask = 1UL << (unsigned)node;
    long mb = mbind(ptr, aligned_size, MPOL_BIND, &nodemask, sizeof(nodemask) * CHAR_BIT, MPOL_MF_MOVE);
    if (mb != 0 && err_out) *err_out = errno;
  }

  return ptr;
}

static void *g_pool_base = NULL;
static size_t g_pool_capacity = 0;
static size_t g_pool_offset = 0;
static size_t g_pool_peak = 0;
static size_t g_pool_total_allocs = 0;

int dida_hbm_pool_init_from_env(void) {
  dida_hbm_pool_destroy();

  const char *e = getenv("DIDA_HBM_SIZE_GB");
  if (!e || !*e) return 1;

  char *end = NULL;
  double gb = strtod(e, &end);
  if (end == e || gb <= 0.0) return 1;

  const double max_gb = (double)SIZE_MAX / (1024.0 * 1024.0 * 1024.0);
  if (gb > max_gb) gb = max_gb;

  size_t nbytes = (size_t)(gb * 1024.0 * 1024.0 * 1024.0);
  if (nbytes == 0) return 1;

  int err = 0;
  g_pool_base = map_hbm_hugepage_region(nbytes, &err);
  if (!g_pool_base) {
    fprintf(stderr, "[dida_hbm_pool] mmap failed: want %.4f GiB (%zu B) err=%d\n", gb, nbytes, err);
    return -1;
  }

  size_t page_size = 2u * 1024u * 1024u;
  g_pool_capacity = (nbytes + page_size - 1u) & ~(page_size - 1u);
  g_pool_offset = 0;
  g_pool_peak = 0;
  g_pool_total_allocs = 0;
  return 0;
}

int dida_hbm_pool_active(void) { return g_pool_base != NULL && g_pool_capacity > 0; }

void dida_hbm_pool_reset(void) { g_pool_offset = 0; }

void dida_hbm_pool_destroy(void) {
  if (g_pool_base && g_pool_capacity > 0) munmap(g_pool_base, g_pool_capacity);
  g_pool_base = NULL;
  g_pool_capacity = 0;
  g_pool_offset = 0;
  g_pool_peak = 0;
  g_pool_total_allocs = 0;
}

void *dida_hbm_pool_alloc(size_t nbytes, size_t align) {
  if (!dida_hbm_pool_active()) {
    fprintf(stderr, "[dida_hbm_pool] alloc failed: pool inactive (set DIDA_HBM_SIZE_GB or call init)\n");
    return NULL;
  }
  if (nbytes == 0) {
    fprintf(stderr, "[dida_hbm_pool] alloc failed: nbytes==0\n");
    return NULL;
  }
  if (align == 0) align = 64u;

  size_t start = align_up(g_pool_offset, align);
  if (start < g_pool_offset || start + nbytes < start) {
    fprintf(stderr, "[dida_hbm_pool] alloc failed: size overflow (nbytes=%zu align=%zu)\n", nbytes, align);
    return NULL;
  }
  if (start + nbytes > g_pool_capacity) {
    fprintf(stderr, "[dida_hbm_pool] alloc failed: OOM need %zu bytes aligned (used=%zu cap=%zu)\n", start + nbytes,
            g_pool_offset, g_pool_capacity);
    return NULL;
  }

  void *p = (char *)g_pool_base + start;
  g_pool_offset = start + nbytes;
  g_pool_total_allocs++;
  if (g_pool_offset > g_pool_peak) g_pool_peak = g_pool_offset;
  return p;
}

void dida_hbm_pool_get_stats(size_t *used_out, size_t *capacity_out, size_t *peak_used_out, size_t *n_allocs_out) {
  if (used_out) *used_out = g_pool_offset;
  if (capacity_out) *capacity_out = g_pool_capacity;
  if (peak_used_out) *peak_used_out = g_pool_peak;
  if (n_allocs_out) *n_allocs_out = g_pool_total_allocs;
}

#else /* DIDA_HBM_POOL_DISABLED (e.g. Sunway) */

int dida_hbm_pool_init_from_env(void) { return 1; }

int dida_hbm_pool_active(void) { return 0; }

void dida_hbm_pool_reset(void) {}

void dida_hbm_pool_destroy(void) {}

void *dida_hbm_pool_alloc(size_t nbytes, size_t align) {
  (void)nbytes;
  (void)align;
  fprintf(stderr, "[dida_hbm_pool] alloc: disabled on this platform\n");
  return NULL;
}

void dida_hbm_pool_get_stats(size_t *used_out, size_t *capacity_out, size_t *peak_used_out, size_t *n_allocs_out) {
  if (used_out) *used_out = 0;
  if (capacity_out) *capacity_out = 0;
  if (peak_used_out) *peak_used_out = 0;
  if (n_allocs_out) *n_allocs_out = 0;
}

#endif /* DIDA_HBM_POOL_DISABLED */
