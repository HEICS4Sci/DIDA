#ifndef MY_MEMPOOL_H
#define MY_MEMPOOL_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  MY_MEMPOOL_DDR = 0,
  MY_MEMPOOL_HBM = 1
} my_mempool_mem_type_t;

typedef enum {
  MY_MEMPOOL_PAGE_4K = 0,
  MY_MEMPOOL_PAGE_2M = 1
} my_mempool_page_type_t;

typedef enum {
  MY_MEMPOOL_LOG_ERROR = 0,
  MY_MEMPOOL_LOG_INFO = 1
} my_mempool_log_level_t;
/* 环境变量 MY_MEMPOOL_LOG_LEVEL: "info"(默认) 或 "error" */

typedef struct my_mempool my_mempool_t;

typedef struct {
  my_mempool_mem_type_t mem_type;
  my_mempool_page_type_t page_type;
  size_t total_bytes;
  size_t used_bytes;
  size_t peak_used_bytes;
  size_t active_alloc_count;
  size_t total_alloc_count;
  size_t bump_used_bytes;
  size_t remaining_bytes;
} my_mempool_info_t;

int my_mempool_create(my_mempool_t **pool_out, size_t total_bytes,
                      my_mempool_mem_type_t mem_type,
                      my_mempool_page_type_t page_type);

void my_mempool_destroy(my_mempool_t **pool_io);

void *my_mempool_malloc(my_mempool_t *pool, size_t nbytes);

int my_mempool_free(my_mempool_t *pool, void *ptr);

int my_mempool_query(const my_mempool_t *pool, my_mempool_info_t *info_out);

int my_mempool_is_active(const my_mempool_t *pool);

const char *my_mempool_mem_type_name(my_mempool_mem_type_t t);
const char *my_mempool_page_type_name(my_mempool_page_type_t t);

/* -------- Fortran-friendly C ABI -------- */
typedef struct {
  int32_t mem_type;
  int32_t page_type;
  uint64_t total_bytes;
  uint64_t used_bytes;
  uint64_t peak_used_bytes;
  uint64_t active_alloc_count;
  uint64_t total_alloc_count;
  uint64_t bump_used_bytes;
  uint64_t remaining_bytes;
} my_mempool_info_c_t;

int my_mempool_create_c(void **pool_handle, uint64_t total_bytes, int32_t mem_type,
                        int32_t page_type);
void *my_mempool_malloc_c(void *pool_handle, uint64_t nbytes);
int my_mempool_free_c(void *pool_handle, void *ptr);
int my_mempool_query_c(void *pool_handle, my_mempool_info_c_t *out_info);
int my_mempool_destroy_c(void **pool_handle);

#ifdef __cplusplus
}
#endif

#endif /* MY_MEMPOOL_H */
