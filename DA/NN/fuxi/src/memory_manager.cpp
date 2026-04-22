#include "memory_manager.h"
#include <cstdlib>
#include <iostream>
#include <numa.h>

MemoryManager::MemoryManager(dnnl::engine eng) : eng_(eng) {

    if (numa_available() < 0) {
        std::cerr << "NUMA support not available" << std::endl;
        return;
    }

    int cpu = sched_getcpu();
    int node = numa_node_of_cpu(cpu);

    #ifdef FUXI_PERFTEST
    std::cout << "Thread is running on CPU " << cpu 
              << " which belongs to NUMA node " << node << std::endl;
    #endif

    hbm_node_id_ = node + 16;
    ddr_node_id_ = node;
}

void MemoryManager::notice(int tag, dnnl::memory::desc md, MemoryTier tier) {
    tag_to_tier_[tag] = tier;
    auto it = max_size_.find(tag);
    size_t size = md.get_size();
    if (it == max_size_.end()) {
        max_size_[tag] = size;
    } else {
        if (max_size_[tag] < size) {
            max_size_[tag] = size;
        }
    }
}

void MemoryManager::malloc() {
    for (auto it = max_size_.begin(); it != max_size_.end(); it++) {
        int tag = it->first;
        size_t size = it->second;
        MemoryTier tier = tag_to_tier_[tag];
        
        void *raw_ptr = nullptr;
        if (tier == MemoryTier::HBM) {
            // 尝试在 HBM 节点分配内存
            raw_ptr = numa_alloc_onnode(size, hbm_node_id_);
            // 鲁棒性处理：如果 HBM 满了，numa_alloc 会返回 NULL 或分配失败
            if (!raw_ptr) {
                std::cerr << "Warning: HBM allocation failed for tag " << tag << ", falling back to DDR." << std::endl;
                raw_ptr = numa_alloc_onnode(size, ddr_node_id_);
            }
        } else {
            raw_ptr = numa_alloc_onnode(size, ddr_node_id_);
        }

        if (!raw_ptr) throw std::runtime_error("Memory allocation failed!");

        dnnl::memory::desc md(
            {(int64_t)size}, dnnl::memory::data_type::u8, dnnl::memory::format_tag::a
        );
        #ifdef FUXI_VERBOSE
        std::cout << "Allocating memory size " << size << " for tag #" << tag <<std::endl;
        #endif
        memory_pool_.insert({tag, dnnl::memory(md, eng_, raw_ptr)});
    }
}

dnnl::memory MemoryManager::get_memory(int tag, dnnl::memory::desc md) {
    size_t size = md.get_size();
    if (size > max_size_[tag]) {
        throw std::runtime_error("MemoryManager: size too big!");
    }
    return dnnl::memory(md, eng_, memory_pool_[tag].get_data_handle());
}

MemoryManager::~MemoryManager() {
    for (auto& [tag, mem] : memory_pool_) {
        void* ptr = mem.get_data_handle();
        size_t size = max_size_[tag];
        numa_free(ptr, size); // numa 分配必须用 numa_free
    }
}