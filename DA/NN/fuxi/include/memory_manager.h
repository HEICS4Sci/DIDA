#ifndef MEMORY_MANAGER_H
#define MEMORY_MANAGER_H

#include <dnnl.hpp>

enum class MemoryTier {
    HBM,  // 高带宽
    DDR   // 大容量
};

// 用户管理的内存池
// 在模块构造函数中调用notice()告知管理器其需要的内存大小
// 不同tag的内存不可复用
// 完成所有模块构造后调用malloc()，实际完成内存分配
// 执行模块时，调用get_memory获取内存对象
class MemoryManager {
public:
    MemoryManager(dnnl::engine eng);
    
    void notice(int tag, dnnl::memory::desc md, MemoryTier tier = MemoryTier::DDR);
    dnnl::memory get_memory(int tag, dnnl::memory::desc md);
    void malloc();
    ~MemoryManager();
private:
    dnnl::engine eng_;
    std::unordered_map<int, size_t> max_size_;
    std::unordered_map<int, dnnl::memory> memory_pool_;

    int ddr_node_id_;
    int hbm_node_id_;
    std::unordered_map<int, MemoryTier> tag_to_tier_;
};

#endif