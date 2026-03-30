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
static size_t g_pool_page_size = 0;
static int g_pool_use_hugetlb = 1;
static int g_hbm_log_enabled = -1;
// static int g_hbm_log_enabled = 1;
static int str_ieq(const char *a, const char *b);

static int hbm_log_enabled(void) {
  if (g_hbm_log_enabled >= 0) return g_hbm_log_enabled;

  const char *e = getenv("DIDA_HBM_LOG");
  if (!e || !*e) {
    g_hbm_log_enabled = 0;
    return g_hbm_log_enabled;
  }
  if (str_ieq(e, "1") || str_ieq(e, "true") || str_ieq(e, "on") || str_ieq(e, "yes")) {
    g_hbm_log_enabled = 1;
  } else {
    g_hbm_log_enabled = 0;
  }
  return g_hbm_log_enabled;
}

#define HBM_LOGF(...)      \
  do {                     \
    if (hbm_log_enabled()) \
      fprintf(stderr, __VA_ARGS__); \
  } while (0)

static int str_ieq(const char *a, const char *b) {
  if (!a || !b) return 0;
  while (*a && *b) {
    char ca = (char)(*a >= 'A' && *a <= 'Z' ? (*a - 'A' + 'a') : *a);
    char cb = (char)(*b >= 'A' && *b <= 'Z' ? (*b - 'A' + 'a') : *b);
    if (ca != cb) return 0;
    ++a;
    ++b;
  }
  return *a == '\0' && *b == '\0';
}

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

static void parse_page_mode_from_env(size_t *page_size_out, int *use_hugetlb_out, const char **mode_out) {
  const char *mode = getenv("DIDA_HBM_PAGE_SIZE");
  if (!mode || !*mode) {
    *page_size_out = 2u * 1024u * 1024u;
    *use_hugetlb_out = 1;
    *mode_out = "2m(default)";
    return;
  }

  if (str_ieq(mode, "2m") || str_ieq(mode, "2mb") || str_ieq(mode, "2mib")) {
    *page_size_out = 2u * 1024u * 1024u;
    *use_hugetlb_out = 1;
    *mode_out = "2m";
    return;
  }
  if (str_ieq(mode, "4k") || str_ieq(mode, "4kb") || str_ieq(mode, "4kib")) {
    *page_size_out = 4u * 1024u;
    *use_hugetlb_out = 0;
    *mode_out = "4k";
    return;
  }

  HBM_LOGF("[dida_hbm_pool] WARN: unsupported DIDA_HBM_PAGE_SIZE=%s, fallback to 2m hugetlb\n", mode);
  *page_size_out = 2u * 1024u * 1024u;
  *use_hugetlb_out = 1;
  *mode_out = "2m(fallback)";
}

static void *map_hbm_region(size_t nbytes, size_t page_size, int use_hugetlb, int *err_out, int *mbind_err_out) {
  if (err_out) *err_out = 0;
  if (mbind_err_out) *mbind_err_out = 0;
  if (nbytes == 0) return NULL;
  size_t aligned_size = (nbytes + page_size - 1u) & ~(page_size - 1u);

  if (aligned_size < nbytes || aligned_size == 0) {
    if (err_out) *err_out = EINVAL;
    return NULL;
  }

  int mmap_flags = MAP_PRIVATE | MAP_ANONYMOUS;
  if (use_hugetlb) mmap_flags |= (MAP_HUGETLB | MAP_HUGE_2MB);

  void *ptr = mmap(NULL, aligned_size, PROT_READ | PROT_WRITE, mmap_flags, -1, 0);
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
    if (mb != 0 && mbind_err_out) *mbind_err_out = errno;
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

  size_t page_size = 0;
  int use_hugetlb = 1;
  const char *page_mode = NULL;
  parse_page_mode_from_env(&page_size, &use_hugetlb, &page_mode);

  HBM_LOGF("[dida_hbm_pool] init request: size=%.4f GiB (%zu B), page_mode=%s, hbm_node=%d fallback_node=%d\n", gb,
           nbytes, page_mode, HBM_NODE, HBM_FALLBACK_NODE);

  int err = 0;
  int mbind_err = 0;
  g_pool_base = map_hbm_region(nbytes, page_size, use_hugetlb, &err, &mbind_err);
  if (!g_pool_base) {
    HBM_LOGF("[dida_hbm_pool] mmap failed: want %.4f GiB (%zu B), page_mode=%s err=%d\n", gb, nbytes, page_mode,
             err);
    return -1;
  }

  g_pool_capacity = (nbytes + page_size - 1u) & ~(page_size - 1u);
  g_pool_page_size = page_size;
  g_pool_use_hugetlb = use_hugetlb;
  g_pool_offset = 0;
  g_pool_peak = 0;
  g_pool_total_allocs = 0;
  HBM_LOGF("[dida_hbm_pool] mmap ok: base=%p cap=%zu B page=%zu B mode=%s\n", g_pool_base, g_pool_capacity,
           g_pool_page_size, g_pool_use_hugetlb ? "hugetlb" : "base");
  if (mbind_err != 0) {
    HBM_LOGF("[dida_hbm_pool] WARN: mbind failed err=%d; allocation continues without strict NUMA bind\n",
             mbind_err);
  }
  return 0;
}

int dida_hbm_pool_active(void) { return g_pool_base != NULL && g_pool_capacity > 0; }

void dida_hbm_pool_reset(void) { g_pool_offset = 0; }

void dida_hbm_pool_destroy(void) {
  if (g_pool_base && g_pool_capacity > 0) munmap(g_pool_base, g_pool_capacity);
  g_pool_base = NULL;
  g_pool_capacity = 0;
  g_pool_page_size = 0;
  g_pool_offset = 0;
  g_pool_peak = 0;
  g_pool_total_allocs = 0;
}

void *dida_hbm_pool_alloc(size_t nbytes, size_t align) {
  if (!dida_hbm_pool_active()) {
    HBM_LOGF("[dida_hbm_pool] alloc failed: pool inactive (set DIDA_HBM_SIZE_GB or call init)\n");
    return NULL;
  }
  if (nbytes == 0) {
    HBM_LOGF("[dida_hbm_pool] alloc failed: nbytes==0\n");
    return NULL;
  }
  if (align == 0) align = 64u;

  size_t start = align_up(g_pool_offset, align);
  if (start < g_pool_offset || start + nbytes < start) {
    HBM_LOGF("[dida_hbm_pool] alloc failed: size overflow (nbytes=%zu align=%zu)\n", nbytes, align);
    return NULL;
  }
  if (start + nbytes > g_pool_capacity) {
    HBM_LOGF("[dida_hbm_pool] alloc failed: OOM need %zu bytes aligned (used=%zu cap=%zu)\n", start + nbytes,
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
  const char *e = getenv("DIDA_HBM_LOG");
  if (e && *e && (strcmp(e, "1") == 0 || strcmp(e, "true") == 0 || strcmp(e, "on") == 0 || strcmp(e, "yes") == 0)) {
    fprintf(stderr, "[dida_hbm_pool] alloc: disabled on this platform\n");
  }
  return NULL;
}

void dida_hbm_pool_get_stats(size_t *used_out, size_t *capacity_out, size_t *peak_used_out, size_t *n_allocs_out) {
  if (used_out) *used_out = 0;
  if (capacity_out) *capacity_out = 0;
  if (peak_used_out) *peak_used_out = 0;
  if (n_allocs_out) *n_allocs_out = 0;
}

#endif /* DIDA_HBM_POOL_DISABLED */
