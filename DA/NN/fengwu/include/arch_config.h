#ifndef FENGWU_ARCH_CONFIG_H
#define FENGWU_ARCH_CONFIG_H

/**
 * 架构配置宏定义
 * 
 * 通过宏定义选择不同架构的实现分支：
 * - ARCH_920F: 920F平台，使用oneDNN库
 * - ARCH_X86: x86平台，使用oneDNN库（不使用最新优化）
 * - ARCH_SW: 神威平台，使用swdnn/swblas库
 * 
 * 这些宏在CMakeLists.txt中根据平台自动定义
 */

// 确保只有一个架构宏被定义
#if defined(ARCH_920F) && defined(ARCH_X86)
#error "Cannot define both ARCH_920F and ARCH_X86"
#endif
#if defined(ARCH_920F) && defined(ARCH_SW)
#error "Cannot define both ARCH_920F and ARCH_SW"
#endif
#if defined(ARCH_X86) && defined(ARCH_SW)
#error "Cannot define both ARCH_X86 and ARCH_SW"
#endif

// 如果没有定义任何架构宏，默认使用920F（向后兼容）
#if !defined(ARCH_920F) && !defined(ARCH_X86) && !defined(ARCH_SW)
#define ARCH_920F
#endif

// 根据架构宏定义后端库宏
#if defined(ARCH_920F) || defined(ARCH_X86)
    #ifndef USE_ONEDNN
    #define USE_ONEDNN
    #endif
#elif defined(ARCH_SW)
    #define USE_SWDNN
    #define USE_SWBLAS
    #ifdef __sw_64__
        #define USE_ATHREAD
    #endif
#endif

// 架构特性定义
#if defined(ARCH_920F)
    #define ARCH_NAME "920F"
#elif defined(ARCH_X86)
    #define ARCH_NAME "x86"
    // x86不使用最新优化
    #define ARCH_USE_LATEST_OPTIMIZATIONS 0
#elif defined(ARCH_SW)
    #define ARCH_NAME "SW"
#endif

#endif // FENGWU_ARCH_CONFIG_H
