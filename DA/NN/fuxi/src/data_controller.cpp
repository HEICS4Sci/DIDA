#include "data_controller.h"
// #include "utils.hpp"
#include <fstream>
#include <iostream>
#include <numa.h>

#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>

DataController::DataController(dnnl::engine &eng, const std::string& ckpt_path) 
    : eng_(eng), ckpt_path_(ckpt_path) {
    
    int cpu = sched_getcpu();
    int node = numa_node_of_cpu(cpu);
    ddr_node_id_ = node;

    // 仅初始化容器大小，不分配内存
    size_t num_weights = ModelConfig::FILENAMES.size();
    weights_f32_.resize(num_weights);
    weights_bf16_.resize(num_weights);
    is_loaded_f32_.assign(num_weights, false);
    is_loaded_bf16_.assign(num_weights, false);
}

void DataController::load_weight_on_demand_(int id, memory::data_type dt) {
    auto &filenames = ModelConfig::FILENAMES;
    auto &shapes = ModelConfig::SHAPES;

    auto weight_md = dnnl::memory::desc(shapes[id], dt, get_format_tag_(shapes[id].size(), filenames[id]));
    size_t bytes = weight_md.get_size();

    std::string filename = ckpt_path_ + (dt == dnnl::memory::data_type::f32 ? "/weights_f32/" : "/weights/") + filenames[id];

    // NUMA 分配
    void* raw_ptr = numa_alloc_onnode(bytes, ddr_node_id_);
    if (!raw_ptr) throw std::runtime_error("NUMA allocation failed for " + filenames[id]);

    int fd = open(filename.c_str(), O_RDONLY);
    if (fd < 0) {
        numa_free(raw_ptr, bytes);
        throw std::runtime_error("Failed to open " + filename);
    }
    
    ssize_t read_bytes = read(fd, raw_ptr, bytes);
    close(fd);

    if (read_bytes != (ssize_t)bytes) {
        numa_free(raw_ptr, bytes);
        throw std::runtime_error("Read size mismatch for " + filename);
    }

    if (dt == dnnl::memory::data_type::f32) {
        weights_f32_[id] = dnnl::memory(weight_md, eng_, raw_ptr);
        is_loaded_f32_[id] = true;
    } else if (dt == dnnl::memory::data_type::bf16) {
        weights_bf16_[id] = dnnl::memory(weight_md, eng_, raw_ptr);
        is_loaded_bf16_[id] = true;
    } else {
        numa_free(raw_ptr, bytes);
        throw std::runtime_error("Unsupported dtype in DataController");
    }

    #ifdef FUXI_VERBOSE
    std::cout << "[LazyLoad] Loaded " << filenames[id] << " to NUMA node " << ddr_node_id_ << std::endl;
    #endif
}

dnnl::memory::format_tag DataController::get_format_tag_(int ndim, const std::string &name) {
    // ATTENTION: This only works for the given model
    switch(ndim) {
        case 1:
        return dnnl::memory::format_tag::a;
        case 2:
        return dnnl::memory::format_tag::ab;
        case 4:
        return dnnl::memory::format_tag::abcd;
        default:
        return dnnl::memory::format_tag::any;
    }
}


// void DataController::extract_data_() {
//     auto &filenames = ModelConfig::FILENAMES;
//     auto &shapes = ModelConfig::SHAPES;
//     auto &names_to_id = ModelConfig::NAMES_TO_ID;

//     weights_.resize(filenames.size());

//     for (unsigned i = 0; i < filenames.size(); i++) {
//         auto dt = dnnl::memory::data_type::f32;
//         auto weight_md = dnnl::memory::desc(
//             shapes[i], dt, get_format_tag_(shapes[i].size(), filenames[i])
//         );
//         size_t bytes = weight_md.get_size();

//         // 1. 获取完整路径
//         std::string filename = ckpt_path_ + "/weights_f32/" + filenames[i];

//         // 2. 优化：直接在目标节点（如 HBM）分配内存
//         // 假设你希望权重常驻在 DDR 或 HBM，可以参考 MemoryManager 的逻辑
//         // 这里使用简单的 numa_alloc_onnode 以保证计算时的高带宽
//         void* raw_ptr = numa_alloc_onnode(bytes, ddr_node_id_); // 建议权重放 DDR，如果 HBM 够大再放 HBM

//         // 3. 使用高效的文件 IO
//         int fd = open(filename.c_str(), O_RDONLY);
//         if (fd < 0) throw std::runtime_error("Failed to open " + filename);
        
//         // 直接读取到目标内存指针，跳过 std::vector 拷贝
//         ssize_t read_bytes = read(fd, raw_ptr, bytes);
//         if (read_bytes != (ssize_t)bytes) {
//             close(fd);
//             numa_free(raw_ptr, bytes);
//             throw std::runtime_error("Read size mismatch for " + filename);
//         }
//         close(fd);

//         // 4. 构建 dnnl::memory，接管该指针
//         weights_f32_[i] = dnnl::memory(weight_md, eng_, raw_ptr);
//         is_loaded_f32_[i] = true;

//         #ifdef FUXI_VERBOSE
//         std::cout << "Loaded " << filenames[i] << " (" << bytes / 1024.0 / 1024.0 << " MB) to NUMA node " << ddr_node_id_ << std::endl;
//         #endif
//     }
// }

dnnl::memory DataController::get_memory(const std::string& weight_name, memory::data_type dt) {
    auto &names_to_id = ModelConfig::NAMES_TO_ID;
    auto it = names_to_id.find(weight_name);
    
    if (it == names_to_id.end()) {
        throw std::runtime_error("Weight name not found: " + weight_name);
    }

    int id = it->second;

    // 关键逻辑：如果没加载，则现在读取
    if (dt == dnnl::memory::data_type::f32) {
        if (!is_loaded_f32_[id]) load_weight_on_demand_(id, dt);
        return weights_f32_[id];
    } else if (dt == dnnl::memory::data_type::bf16) {
        if (!is_loaded_bf16_[id]) load_weight_on_demand_(id, dt);
        return weights_bf16_[id];
    } else {
        throw std::runtime_error("Unsupported dtype in get_memory");
    }
}

DataController::~DataController() {
    for (size_t i = 0; i < weights_f32_.size(); ++i) {
        if (is_loaded_f32_[i] && weights_f32_[i]) {
            void* ptr = weights_f32_[i].get_data_handle();
            size_t size = weights_f32_[i].get_desc().get_size();
            numa_free(ptr, size);
        }
        if (is_loaded_bf16_[i] && weights_bf16_[i]) {
            void* ptr = weights_bf16_[i].get_data_handle();
            size_t size = weights_bf16_[i].get_desc().get_size();
            numa_free(ptr, size);
        }
    }
}

// DataReorderPack DataController::get_reorder_pack_f32(const std::string& weight_name) {
//     auto weight_bf16 = get_memory(weight_name);
//     auto weight_f32_md = dnnl::memory::desc(
//         weight_bf16.get_desc().get_dims(), dnnl::memory::data_type::f32,
//         weight_bf16.get_desc().get_strides()
//     );
//     auto reorder_pd = dnnl::reorder::primitive_desc(
//         eng_, weight_bf16.get_desc(), eng_, weight_f32_md 
//     );
//     auto weight_f32 = dnnl::memory(weight_f32_md, eng_);
//     std::unordered_map<int, dnnl::memory> args;
//     args.insert({
//         DNNL_ARG_SRC, weight_bf16
//     });
//     args.insert({
//         DNNL_ARG_DST, weight_f32
//     });
//     return {weight_f32, args, dnnl::reorder(reorder_pd)};
// }