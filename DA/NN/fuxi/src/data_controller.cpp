#include "data_controller.h"
// #include "utils.hpp"
#include <fstream>
#include <iostream>
#include <numa.h>

#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>

DataController::DataController(dnnl::engine &eng, const std::string& ckpt_path, memory::data_type dt) : eng_(eng) {
    dt_ = dt;
    ckpt_path_ = ckpt_path;
    int cpu = sched_getcpu();
    int node = numa_node_of_cpu(cpu);
    hbm_node_id_ = node + 16;
    ddr_node_id_ = node;
    // std::ifstream file(meta_file_path);
    // if (!file.is_open()) {
    //     throw std::runtime_error("Cannot open data meta file: " + meta_file_path);
    // }
    // try {
    //     file >> meta_;
    // } catch (const nlohmann::json::parse_error& e) {
    //     throw std::runtime_error("JSON parse error: " + std::string(e.what()));
    // }

    extract_data_();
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


void DataController::extract_data_() {
    auto &filenames = ModelConfig::FILENAMES;
    auto &shapes = ModelConfig::SHAPES;
    auto &names_to_id = ModelConfig::NAMES_TO_ID;

    weights_.resize(filenames.size());

    for (unsigned i = 0; i < filenames.size(); i++) {
        auto weight_md = dnnl::memory::desc(
            shapes[i], dt_, get_format_tag_(shapes[i].size(), filenames[i])
        );
        size_t bytes = weight_md.get_size();

        // 1. 获取完整路径
        std::string filename = ckpt_path_ + (dt_ == dnnl::memory::data_type::f32 ? "/weights_f32/" : "/weights/") + filenames[i];

        // 2. 优化：直接在目标节点（如 HBM）分配内存
        // 假设你希望权重常驻在 DDR 或 HBM，可以参考 MemoryManager 的逻辑
        // 这里使用简单的 numa_alloc_onnode 以保证计算时的高带宽
        void* raw_ptr = numa_alloc_onnode(bytes, ddr_node_id_); // 建议权重放 DDR，如果 HBM 够大再放 HBM

        // 3. 使用高效的文件 IO
        int fd = open(filename.c_str(), O_RDONLY);
        if (fd < 0) throw std::runtime_error("Failed to open " + filename);
        
        // 直接读取到目标内存指针，跳过 std::vector 拷贝
        ssize_t read_bytes = read(fd, raw_ptr, bytes);
        if (read_bytes != (ssize_t)bytes) {
            close(fd);
            numa_free(raw_ptr, bytes);
            throw std::runtime_error("Read size mismatch for " + filename);
        }
        close(fd);

        // 4. 构建 dnnl::memory，接管该指针
        weights_[i] = dnnl::memory(weight_md, eng_, raw_ptr);

        #ifdef FUXI_VERBOSE
        std::cout << "Loaded " << filenames[i] << " (" << bytes / 1024.0 / 1024.0 << " MB) to NUMA node " << ddr_node_id_ << std::endl;
        #endif
    }
}

dnnl::memory DataController::get_memory(const std::string& weight_name) {
    auto &names_to_id = ModelConfig::NAMES_TO_ID;
    auto it = names_to_id.find(weight_name);
    if (it == names_to_id.end()) {
        throw std::runtime_error("Weight name not found: " + weight_name);
    } else {
        int id = it->second;
        return weights_[id];
    }
}

DataController::~DataController() {
    for (auto &mem : weights_) {
        if (mem) {
            void* ptr = mem.get_data_handle();
            size_t size = mem.get_desc().get_size();
            numa_free(ptr, size); // 必须释放，否则内存泄漏
            mem = dnnl::memory();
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