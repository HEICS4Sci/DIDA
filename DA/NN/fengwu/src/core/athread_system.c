#include "athread_utils.h"
#include <stdio.h>
#include "fengwu_log.h"

#ifdef __sw_64__

static int athread_system_initialized = 0;

void athread_system_init(void) {
    if (athread_system_initialized) {
        return;
    }
    
    fengwu_printf("=== Initializing Athread System ===\n");
    
    // 初始化哈希表
    athread_hash_table_init();
    
    // 使用swblas的spawn proxy（如果需要的话）
    // athread_ensure_spawn_proxy_init();
    
    athread_system_initialized = 1;
    
    fengwu_printf("=== Athread System Initialized ===\n");
    fengwu_printf("  CPEs: %d\n", ATHREAD_NUM_CPES);
    fengwu_printf("  Total cores: %d\n", ATHREAD_TOTAL_CORES);
    fengwu_printf("  Using swblas spawn proxy\n");
    fengwu_printf("===================================\n");
}

void athread_system_finalize(void) {
    if (!athread_system_initialized) {
        return;
    }
    
    fengwu_printf("[Athread] Finalizing system...\n");
    
    // 等待所有从核完成（如果有正在运行的任务）
    // spawn_proxy_join();  // 不需要了，使用 athread_join()
    
    // 打印哈希表统计
    athread_hash_table_print();
    
    athread_system_initialized = 0;
    
    fengwu_printf("[Athread] System finalized\n");
}

int athread_is_available(void) {
    return 1;
}

#else // !__sw_64__

void athread_system_init(void) {
    fengwu_printf("[Athread] Not available on this platform\n");
}

void athread_system_finalize(void) {}

int athread_is_available(void) {
    return 0;
}

#endif // __sw_64__
