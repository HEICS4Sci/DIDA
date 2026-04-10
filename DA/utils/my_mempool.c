#define _GNU_SOURCE
#include "my_mempool.h"

#include <errno.h>
#include <limits.h>
#include <numa.h>
#include <numaif.h>
#include <sched.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <sys/mman.h>
#include <unistd.h>

#ifndef MAP_HUGE_SHIFT
#define MAP_HUGE_SHIFT 26
#endif
#ifndef MAP_HUGE_2MB
#define MAP_HUGE_2MB (21 << MAP_HUGE_SHIFT)
#endif

#define DDR_NODE_MIN 0
#define DDR_NODE_MAX 15
#define HBM_NODE_MIN 16
#define HBM_NODE_MAX 31
#define MY_MEMPOOL_DEFAULT_ALIGN 256u

typedef struct {
  void *ptr;
  size_t start;
  size_t size;
  int active;
} alloc_rec_t;

struct my_mempool {
  void *base;
  size_t capacity;
  size_t offset;
  size_t active_bytes;
  size_t peak_active_bytes;
  size_t active_alloc_count;
  size_t total_alloc_count;
  my_mempool_mem_type_t mem_type;
  my_mempool_page_type_t page_type;
  size_t page_size;
  alloc_rec_t *records;
  size_t rec_count;
  size_t rec_cap;
};

static int g_numa_ok = -1;
static int g_log_level_inited = 0;
static int g_log_level = MY_MEMPOOL_LOG_INFO;

static int my_mempool_get_log_level(void) {
  if (g_log_level_inited) return g_log_level;
  g_log_level_inited = 1;
  const char *v = getenv("MY_MEMPOOL_LOG_LEVEL");
  if (!v || !*v) {
    g_log_level = MY_MEMPOOL_LOG_INFO;
    return g_log_level;
  }
  if (strcasecmp(v, "error") == 0) {
    g_log_level = MY_MEMPOOL_LOG_ERROR;
    return g_log_level;
  }
  if (strcmp(v, "0") == 0) {
    g_log_level = MY_MEMPOOL_LOG_ERROR;
    return g_log_level;
  }
  if (strcasecmp(v, "info") == 0) {
    g_log_level = MY_MEMPOOL_LOG_INFO;
    return g_log_level;
  }
  if (strcmp(v, "1") == 0) {
    g_log_level = MY_MEMPOOL_LOG_INFO;
    return g_log_level;
  }
  if (strcasecmp(v, "debug") == 0 || strcmp(v, "2") == 0) {
    g_log_level = 2;
    return g_log_level;
  }
  /* 非法值默认按 info 处理，方便排查配置问题。 */
  g_log_level = MY_MEMPOOL_LOG_INFO;
  fprintf(stderr,
          "[my_mempool] invalid MY_MEMPOOL_LOG_LEVEL=%s, fallback to info\n",
          v);
  return g_log_level;
}

static int my_mempool_log_info_enabled(void) {
  return my_mempool_get_log_level() >= MY_MEMPOOL_LOG_INFO;
}

static int my_mempool_log_debug_enabled(void) {
  return my_mempool_get_log_level() >= 2;
}

#define MY_MEMPOOL_LOG_INFO(...)                       \
  do {                                                 \
    if (my_mempool_log_info_enabled()) {               \
      fprintf(stderr, __VA_ARGS__);                    \
    }                                                  \
  } while (0)

#define MY_MEMPOOL_LOG_ERROR(...)                      \
  do {                                                 \
    fprintf(stderr, __VA_ARGS__);                      \
  } while (0)

#define MY_MEMPOOL_LOG_DEBUG(...)                      \
  do {                                                 \
    if (my_mempool_log_debug_enabled()) {              \
      fprintf(stderr, __VA_ARGS__);                    \
    }                                                  \
  } while (0)

static int ensure_numa(void) {
  if (g_numa_ok >= 0) return g_numa_ok;
  g_numa_ok = (numa_available() >= 0) ? 1 : 0;
  return g_numa_ok;
}

static size_t align_up(size_t x, size_t a) {
  if (a == 0) return x;
  if ((a & (a - 1u)) != 0) return x;
  return (x + a - 1u) & ~(a - 1u);
}

static size_t page_size_from_type(my_mempool_page_type_t t) {
  if (t == MY_MEMPOOL_PAGE_2M) return 2u * 1024u * 1024u;
  long ps = sysconf(_SC_PAGESIZE);
  if (ps <= 0) ps = 4096;
  return (size_t)ps;
}

const char *my_mempool_mem_type_name(my_mempool_mem_type_t t) {
  return (t == MY_MEMPOOL_HBM) ? "HBM" : "DDR";
}

const char *my_mempool_page_type_name(my_mempool_page_type_t t) {
  return (t == MY_MEMPOOL_PAGE_2M) ? "2M" : "4K";
}

static int resolve_bind_node(my_mempool_mem_type_t mem_type, int *node_out) {
  if (node_out) *node_out = -1;
  if (!ensure_numa()) return -1;

  int cpu = sched_getcpu();
  if (cpu < 0) return -1;
  int cur = numa_node_of_cpu(cpu);
  if (cur < DDR_NODE_MIN || cur > DDR_NODE_MAX) return -1;

  int node = (mem_type == MY_MEMPOOL_HBM) ? (cur + 16) : cur;
  int maxn = numa_max_node();
  if (maxn >= 0 && node > maxn) return -1;
  if (node < 0) return -1;
  if (numa_node_size64((unsigned int)node, NULL) <= 0) return -1;
  if (node_out) *node_out = node;
  return 0;
}

static void read_hugepage_info(long *free_pages_out, long *size_kb_out) {
  if (free_pages_out) *free_pages_out = -1;
  if (size_kb_out) *size_kb_out = -1;
  FILE *fp = fopen("/proc/meminfo", "r");
  if (!fp) return;
  char line[256];
  while (fgets(line, sizeof(line), fp) != NULL) {
    long v = -1;
    if (sscanf(line, "HugePages_Free: %ld", &v) == 1) {
      if (free_pages_out) *free_pages_out = v;
      continue;
    }
    if (sscanf(line, "Hugepagesize: %ld kB", &v) == 1) {
      if (size_kb_out) *size_kb_out = v;
      continue;
    }
  }
  fclose(fp);
}

static void query_system_mem(my_mempool_mem_type_t mem_type, long long *total_out,
                             long long *free_out) {
  if (total_out) *total_out = -1;
  if (free_out) *free_out = -1;
  if (!ensure_numa()) return;

  long long total = 0;
  long long freev = 0;
  int maxn = numa_max_node();
  if (maxn < 0) return;

  int start = (mem_type == MY_MEMPOOL_HBM) ? HBM_NODE_MIN : DDR_NODE_MIN;
  int end = (mem_type == MY_MEMPOOL_HBM) ? HBM_NODE_MAX : DDR_NODE_MAX;

  int hit = 0;
  for (int n = start; n <= end && n <= maxn; ++n) {
    long long node_free = 0;
    long long node_total = numa_node_size64((unsigned int)n, &node_free);
    if (node_total > 0) {
      total += node_total;
      if (node_free > 0) freev += node_free;
      hit = 1;
    }
  }

  if (!hit) {
    for (int n = 0; n <= maxn; ++n) {
      long long node_free = 0;
      long long node_total = numa_node_size64((unsigned int)n, &node_free);
      if (node_total <= 0) continue;
      if (mem_type == MY_MEMPOOL_HBM) {
        if (n < HBM_NODE_MIN) continue;
      } else {
        if (n >= HBM_NODE_MIN && n <= HBM_NODE_MAX) continue;
      }
      total += node_total;
      if (node_free > 0) freev += node_free;
    }
  }

  if (total_out) *total_out = total;
  if (free_out) *free_out = freev;
}

static void print_system_status(my_mempool_mem_type_t mem_type,
                                my_mempool_page_type_t page_type) {
  long long sys_total = -1, sys_free = -1;
  query_system_mem(mem_type, &sys_total, &sys_free);
  MY_MEMPOOL_LOG_ERROR(
      "[my_mempool] system %s memory total=%lld B (%.3f GiB), free=%lld B (%.3f GiB)\n",
      my_mempool_mem_type_name(mem_type), sys_total,
      sys_total > 0 ? (double)sys_total / (1024.0 * 1024.0 * 1024.0) : -1.0, sys_free,
      sys_free > 0 ? (double)sys_free / (1024.0 * 1024.0 * 1024.0) : -1.0);
  if (page_type == MY_MEMPOOL_PAGE_2M) {
    long hp_free = -1, hp_kb = -1;
    read_hugepage_info(&hp_free, &hp_kb);
    if (hp_free >= 0 && hp_kb > 0) {
      double hp_free_gb = (double)hp_free * (double)hp_kb * 1024.0 /
                          (1024.0 * 1024.0 * 1024.0);
      MY_MEMPOOL_LOG_ERROR(
          "[my_mempool] hugepage global free=%ld pages, size=%ld kB (~%.3f GiB)\n",
          hp_free, hp_kb, hp_free_gb);
    }
  }
}

static int try_bind_memory(void *ptr, size_t len, my_mempool_mem_type_t mem_type) {
  int node = -1;
  if (resolve_bind_node(mem_type, &node) != 0 || node < 0) return -1;
  MY_MEMPOOL_LOG_INFO(
      "[my_mempool] create info: try mbind ptr=%p len=%zu type=%s target_node=%d\n",
      ptr, len, my_mempool_mem_type_name(mem_type), node);
  unsigned long nodemask = 1UL << (unsigned int)node;
  long rc = mbind(ptr, len, MPOL_BIND, &nodemask, sizeof(nodemask) * CHAR_BIT,
                  MPOL_MF_MOVE);
  if (rc != 0) return -1;
  return 0;
}

int my_mempool_create(my_mempool_t **pool_out, size_t total_bytes,
                      my_mempool_mem_type_t mem_type,
                      my_mempool_page_type_t page_type) {
  if (!pool_out || total_bytes == 0) {
    MY_MEMPOOL_LOG_ERROR(
        "[my_mempool] create failed: invalid arguments pool_out=%p total_bytes=%zu type=%s page=%s\n",
        (void *)pool_out, total_bytes, my_mempool_mem_type_name(mem_type),
        my_mempool_page_type_name(page_type));
    print_system_status(mem_type, page_type);
    return -1;
  }
  if (mem_type != MY_MEMPOOL_DDR && mem_type != MY_MEMPOOL_HBM) {
    MY_MEMPOOL_LOG_ERROR("[my_mempool] create failed: invalid mem_type=%d\n", (int)mem_type);
    return -1;
  }
  if (page_type != MY_MEMPOOL_PAGE_4K && page_type != MY_MEMPOOL_PAGE_2M) {
    MY_MEMPOOL_LOG_ERROR("[my_mempool] create failed: invalid page_type=%d\n", (int)page_type);
    return -1;
  }

  size_t page_size = page_size_from_type(page_type);
  size_t aligned_cap = align_up(total_bytes, page_size);
  if (aligned_cap < total_bytes || aligned_cap == 0) {
    MY_MEMPOOL_LOG_ERROR("[my_mempool] create failed: total_bytes overflow (%zu)\n", total_bytes);
    print_system_status(mem_type, page_type);
    return -1;
  }

  int flags = MAP_PRIVATE | MAP_ANONYMOUS;
  if (page_type == MY_MEMPOOL_PAGE_2M) flags |= MAP_HUGETLB | MAP_HUGE_2MB;
  MY_MEMPOOL_LOG_INFO(
      "[my_mempool] create info: request type=%s page=%s req=%zuB aligned=%zuB page_size=%zu flags=0x%x\n",
      my_mempool_mem_type_name(mem_type), my_mempool_page_type_name(page_type),
      total_bytes, aligned_cap, page_size, flags);

  void *base = mmap(NULL, aligned_cap, PROT_READ | PROT_WRITE, flags, -1, 0);
  if (base == MAP_FAILED) {
    int e = errno;
    MY_MEMPOOL_LOG_ERROR(
        "[my_mempool] create failed: mmap errno=%d (%s), req=%zu B align=%zu B type=%s page=%s\n",
        e, strerror(e), total_bytes, aligned_cap, my_mempool_mem_type_name(mem_type),
        my_mempool_page_type_name(page_type));
    print_system_status(mem_type, page_type);
    return -1;
  }
  MY_MEMPOOL_LOG_INFO("[my_mempool] create info: mmap ok base=%p len=%zu\n", base,
                      aligned_cap);

  if (try_bind_memory(base, aligned_cap, mem_type) != 0) {
    MY_MEMPOOL_LOG_INFO(
        "[my_mempool] create warning: mbind failed, continue with unbound mapping.\n");
  } else {
    MY_MEMPOOL_LOG_INFO("[my_mempool] create info: mbind ok base=%p len=%zu\n", base,
                        aligned_cap);
  }

  my_mempool_t *pool = (my_mempool_t *)calloc(1, sizeof(*pool));
  if (!pool) {
    munmap(base, aligned_cap);
    MY_MEMPOOL_LOG_ERROR("[my_mempool] create failed: no memory for pool meta.\n");
    return -1;
  }

  pool->records = (alloc_rec_t *)calloc(128u, sizeof(alloc_rec_t));
  if (!pool->records) {
    munmap(base, aligned_cap);
    free(pool);
    MY_MEMPOOL_LOG_ERROR("[my_mempool] create failed: no memory for allocation records.\n");
    return -1;
  }
  pool->rec_cap = 128u;

  pool->base = base;
  pool->capacity = aligned_cap;
  pool->offset = 0;
  pool->active_bytes = 0;
  pool->peak_active_bytes = 0;
  pool->active_alloc_count = 0;
  pool->total_alloc_count = 0;
  pool->mem_type = mem_type;
  pool->page_type = page_type;
  pool->page_size = page_size;

  *pool_out = pool;
  MY_MEMPOOL_LOG_INFO(
      "[my_mempool] create ok: pool=%p base=%p type=%s page=%s capacity=%zu B (%.3f GiB)\n",
      (void *)pool, base, my_mempool_mem_type_name(mem_type),
      my_mempool_page_type_name(page_type), aligned_cap,
      (double)aligned_cap / (1024.0 * 1024.0 * 1024.0));
  return 0;
}

static int ensure_record_capacity(my_mempool_t *pool) {
  if (pool->rec_count < pool->rec_cap) return 0;
  size_t new_cap = pool->rec_cap * 2u;
  alloc_rec_t *nr = (alloc_rec_t *)realloc(pool->records, new_cap * sizeof(*nr));
  if (!nr) return -1;
  memset(nr + pool->rec_cap, 0, (new_cap - pool->rec_cap) * sizeof(*nr));
  pool->records = nr;
  pool->rec_cap = new_cap;
  return 0;
}

void *my_mempool_malloc(my_mempool_t *pool, size_t nbytes) {
  if (!pool || !pool->base || nbytes == 0) return NULL;
  size_t align = MY_MEMPOOL_DEFAULT_ALIGN;
  size_t start = align_up(pool->offset, align);
  if (start < pool->offset || start + nbytes < start) {
    MY_MEMPOOL_LOG_ERROR("[my_mempool] malloc failed: overflow nbytes=%zu offset=%zu\n", nbytes,
                         pool->offset);
    return NULL;
  }
  if (start + nbytes > pool->capacity) {
    size_t remain = (pool->capacity > pool->offset) ? (pool->capacity - pool->offset) : 0u;
    MY_MEMPOOL_LOG_ERROR(
        "[my_mempool] malloc failed: no space req=%zuB remain=%zuB used=%zuB peak=%zuB active_allocs=%zu total_allocs=%zu type=%s page=%s\n",
        nbytes, remain, pool->active_bytes, pool->peak_active_bytes,
        pool->active_alloc_count, pool->total_alloc_count,
        my_mempool_mem_type_name(pool->mem_type),
        my_mempool_page_type_name(pool->page_type));
    return NULL;
  }
  if (ensure_record_capacity(pool) != 0) {
    MY_MEMPOOL_LOG_ERROR("[my_mempool] malloc failed: record table growth failed.\n");
    return NULL;
  }

  void *p = (char *)pool->base + start;
  pool->offset = start + nbytes;

  alloc_rec_t *rec = &pool->records[pool->rec_count++];
  rec->ptr = p;
  rec->start = start;
  rec->size = nbytes;
  rec->active = 1;

  pool->active_bytes += nbytes;
  pool->active_alloc_count++;
  pool->total_alloc_count++;
  if (pool->active_bytes > pool->peak_active_bytes) {
    pool->peak_active_bytes = pool->active_bytes;
  }
  MY_MEMPOOL_LOG_DEBUG(
      "[my_mempool] malloc ok: pool=%p ptr=%p size=%zu active=%zu remain=%zu bump=%zu\n",
      (void *)pool, p, nbytes, pool->active_bytes,
      (pool->capacity > pool->offset) ? (pool->capacity - pool->offset) : 0u,
      pool->offset);
  return p;
}

int my_mempool_free(my_mempool_t *pool, void *ptr) {
  if (!pool || !pool->base || !ptr) return -1;
  for (size_t i = pool->rec_count; i > 0; --i) {
    alloc_rec_t *rec = &pool->records[i - 1u];
    if (rec->active && rec->ptr == ptr) {
      rec->active = 0;
      if (pool->active_bytes >= rec->size) pool->active_bytes -= rec->size;
      if (pool->active_alloc_count > 0) pool->active_alloc_count--;

      while (pool->rec_count > 0) {
        alloc_rec_t *tail = &pool->records[pool->rec_count - 1u];
        if (tail->active) break;
        if (pool->offset == tail->start + tail->size) {
          pool->offset = tail->start;
        }
        pool->rec_count--;
      }
      MY_MEMPOOL_LOG_DEBUG(
          "[my_mempool] free ok: pool=%p ptr=%p size=%zu active=%zu remain=%zu bump=%zu\n",
          (void *)pool, ptr, rec->size, pool->active_bytes,
          (pool->capacity > pool->offset) ? (pool->capacity - pool->offset) : 0u,
          pool->offset);
      return 0;
    }
  }
  MY_MEMPOOL_LOG_INFO("[my_mempool] free failed: ptr=%p not found in pool=%p\n", ptr,
                      (void *)pool);
  return -1;
}

int my_mempool_query(const my_mempool_t *pool, my_mempool_info_t *info_out) {
  if (!pool || !info_out) return -1;
  info_out->mem_type = pool->mem_type;
  info_out->page_type = pool->page_type;
  info_out->total_bytes = pool->capacity;
  info_out->used_bytes = pool->active_bytes;
  info_out->peak_used_bytes = pool->peak_active_bytes;
  info_out->active_alloc_count = pool->active_alloc_count;
  info_out->total_alloc_count = pool->total_alloc_count;
  info_out->bump_used_bytes = pool->offset;
  info_out->remaining_bytes = (pool->capacity > pool->offset) ? (pool->capacity - pool->offset) : 0u;
  return 0;
}

int my_mempool_is_active(const my_mempool_t *pool) {
  return (pool && pool->base && pool->capacity > 0) ? 1 : 0;
}

void my_mempool_destroy(my_mempool_t **pool_io) {
  if (!pool_io || !*pool_io) return;
  my_mempool_t *pool = *pool_io;
  MY_MEMPOOL_LOG_INFO(
      "[my_mempool] destroy: pool=%p type=%s page=%s capacity=%zu active=%zu peak=%zu total_allocs=%zu\n",
      (void *)pool, my_mempool_mem_type_name(pool->mem_type),
      my_mempool_page_type_name(pool->page_type), pool->capacity,
      pool->active_bytes, pool->peak_active_bytes, pool->total_alloc_count);
  if (pool->base && pool->capacity > 0) {
    munmap(pool->base, pool->capacity);
  }
  free(pool->records);
  memset(pool, 0, sizeof(*pool));
  free(pool);
  *pool_io = NULL;
}

int my_mempool_create_c(void **pool_handle, uint64_t total_bytes, int32_t mem_type,
                        int32_t page_type) {
  if (!pool_handle) return -1;
  my_mempool_t *pool = NULL;
  int rc = my_mempool_create(&pool, (size_t)total_bytes,
                             (my_mempool_mem_type_t)mem_type,
                             (my_mempool_page_type_t)page_type);
  if (rc != 0) return -1;
  *pool_handle = (void *)pool;
  return 0;
}

void *my_mempool_malloc_c(void *pool_handle, uint64_t nbytes) {
  return my_mempool_malloc((my_mempool_t *)pool_handle, (size_t)nbytes);
}

int my_mempool_free_c(void *pool_handle, void *ptr) {
  return my_mempool_free((my_mempool_t *)pool_handle, ptr);
}

int my_mempool_query_c(void *pool_handle, my_mempool_info_c_t *out_info) {
  if (!pool_handle || !out_info) return -1;
  my_mempool_info_t info;
  if (my_mempool_query((my_mempool_t *)pool_handle, &info) != 0) return -1;
  out_info->mem_type = (int32_t)info.mem_type;
  out_info->page_type = (int32_t)info.page_type;
  out_info->total_bytes = (uint64_t)info.total_bytes;
  out_info->used_bytes = (uint64_t)info.used_bytes;
  out_info->peak_used_bytes = (uint64_t)info.peak_used_bytes;
  out_info->active_alloc_count = (uint64_t)info.active_alloc_count;
  out_info->total_alloc_count = (uint64_t)info.total_alloc_count;
  out_info->bump_used_bytes = (uint64_t)info.bump_used_bytes;
  out_info->remaining_bytes = (uint64_t)info.remaining_bytes;
  return 0;
}

int my_mempool_destroy_c(void **pool_handle) {
  if (!pool_handle) return -1;
  my_mempool_destroy((my_mempool_t **)pool_handle);
  return 0;
}
