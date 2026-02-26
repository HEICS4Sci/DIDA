#include "athread_utils.h"
#include <stdio.h>

#ifdef __sw_64__

#include <athread.h>

// 早期初始化函数 - 在main()之前自动调用
__attribute__((constructor(101))) static void early_athread_init(void) {
    static int initialized = 0;
    if (!initialized) {
        athread_init();
        initialized = 1;
        // 不打印信息，避免干扰程序输出
    }
}

// swblas 已经提供了 spawn_proxy 实现，我们直接使用
// 不需要自己实现，只需要声明外部函数

// 外部声明 swblas 提供的函数
extern void spawn_proxy_init(void);
extern void spawn_proxy_run(void (*fnptr)(void*), void* arg);
extern void spawn_proxy_join(void);

// 全局spawn参数 (uncached以确保跨核可见性)
// 注意：这个可能也在swblas中定义了，如果冲突就注释掉
// __uncached SpawnArgs g_spawn_args[ATHREAD_NUM_CPES] __attribute__((aligned(64)));

// Spawn proxy初始化标志
static int spawn_proxy_initialized = 0;

// 我们只提供一个包装函数来确保初始化
void athread_ensure_spawn_proxy_init(void) {
    if (!spawn_proxy_initialized) {
        spawn_proxy_init();
        spawn_proxy_initialized = 1;
        printf("[Athread] Using swblas spawn proxy\n");
    }
}

#else // !__sw_64__

// 非神威平台的空实现
void spawn_proxy_init(void) {
    fprintf(stderr, "Warning: Athread not available on this platform\n");
}

void spawn_proxy_run(void (*fnptr)(void*), void* arg) {
    // 直接在主核执行
    if (fnptr) {
        fnptr(arg);
    }
}

void spawn_proxy_join(void) {
    // 无操作
}

void athread_ensure_spawn_proxy_init(void) {}

#endif // __sw_64__
