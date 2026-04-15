#include "utils.hpp"
#include <fstream>
#include <cmath>
#include <algorithm>

void print_stats(dnnl::memory &mem, dnnl::engine eng, dnnl::stream &stream) {
    // memory::desc stat_md;
    // float *test_ptr = reinterpret_cast<float *>(mem.get_data_handle());
    // switch (mem.get_desc().get_dims().size()) {
    //     case 2:
    //     stat_md = memory::desc(
    //         {1, 1}, mem.get_desc().get_data_type(), memory::format_tag::ab
    //     );
    //     break;
    //     case 3:
    //     stat_md = memory::desc(
    //         {1, 1, 1}, mem.get_desc().get_data_type(), memory::format_tag::abc
    //     );
    //     break;
    //     case 4:
    //     stat_md = memory::desc(
    //         {1, 1, 1, 1}, mem.get_desc().get_data_type(), memory::format_tag::abcd
    //     );
    //     break;
    //     case 5:
    //     stat_md = memory::desc(
    //         {1, 1, 1, 1, 1}, mem.get_desc().get_data_type(), memory::format_tag::abcde
    //     );
    //     break;
    //     case 6:
    //     stat_md = memory::desc(
    //         {1, 1, 1, 1, 1, 1}, mem.get_desc().get_data_type(), memory::format_tag::abcdef
    //     );
    //     break;
    // }
    // memory stat(stat_md, eng);
    // reduction mean(reduction::primitive_desc(
    //     eng, algorithm::reduction_mean, mem.get_desc(), stat_md, 0, 0
    // ));
    // reduction min(reduction::primitive_desc(
    //     eng, algorithm::reduction_min, mem.get_desc(), stat_md, 0, 0
    // ));
    // reduction max(reduction::primitive_desc(
    //     eng, algorithm::reduction_max, mem.get_desc(), stat_md, 0, 0
    // ));
    // mean.execute(stream, {
    //     {DNNL_ARG_SRC, mem}, {DNNL_ARG_DST, stat}
    // });
    // stream.wait();
    // std::cout << "Mean of memory: " << *reinterpret_cast<float*>(stat.get_data_handle()) << std::endl;
    // max.execute(stream, {
    //     {DNNL_ARG_SRC, mem}, {DNNL_ARG_DST, stat}
    // });
    // stream.wait();
    // std::cout << "Max of memory: " << *reinterpret_cast<float*>(stat.get_data_handle()) << std::endl;
    // min.execute(stream, {
    //     {DNNL_ARG_SRC, mem}, {DNNL_ARG_DST, stat}
    // });
    // stream.wait();
    // std::cout << "Min of memory: " << *reinterpret_cast<float*>(stat.get_data_handle()) << std::endl;
}

void print_mean_std(dnnl::memory &mem, const std::string &name) {
    auto dt = mem.get_desc().get_data_type();
    size_t bytes = mem.get_desc().get_size();

    double sum = 0.0;
    double sumsq = 0.0;
    size_t count = 0;

    if (dt == memory::data_type::f32) {
        const float *ptr = static_cast<const float *>(mem.get_data_handle());
        count = bytes / sizeof(float);
        for (size_t i = 0; i < count; ++i) {
            double x = ptr[i];
            sum += x;
            sumsq += x * x;
        }
    } else if (dt == memory::data_type::bf16) {
        const __bf16 *ptr = static_cast<const __bf16 *>(mem.get_data_handle());
        count = bytes / sizeof(__bf16);
        for (size_t i = 0; i < count; ++i) {
            double x = bf16_to_f32_fast(ptr[i]);
            sum += x;
            sumsq += x * x;
        }
    } else {
        std::cout << "[mean/std] " << name << " unsupported dtype=" << static_cast<int>(dt) << std::endl;
        return;
    }

    if (count == 0) {
        std::cout << "[mean/std] " << name << " empty tensor" << std::endl;
        return;
    }

    double mean = sum / static_cast<double>(count);
    double var = sumsq / static_cast<double>(count) - mean * mean;
    double std = std::sqrt(std::max(0.0, var));
    std::cout << "[mean/std] " << name
              << " count=" << count
              << " mean=" << mean
              << " std=" << std
              << std::endl;
}

void print_element(dnnl::memory &mem, std::vector<int> idx) {
    float *base = reinterpret_cast<float *>(mem.get_data_handle());
    std::cout << "Element at [";
    for (int i = 0; i < idx.size(); i++) {
        base += idx[i] * mem.get_desc().get_strides()[i];
        std::cout << idx[i] << ",";
    }
    std::cout << "] = " << *base << std::endl;
}

static std::string test_output_path = "/home/share/zhouyongxiao/eapp_data/fuxi-shy/test_output/";

void output_memory_to_file(dnnl::memory &mem, std::string filename) {
    auto dt = mem.get_desc().get_data_type();
    if (dt == memory::data_type::bf16) {
        filename += ".bf16";
    }
    std::ofstream file(test_output_path + filename);
    size_t size = mem.get_desc().get_size();
    char *handle = reinterpret_cast<char *>(mem.get_data_handle());
    file.write(handle, size);
}

void load_file_to_memory(dnnl::memory mem, std::string filename) {
    std::ifstream file(filename, std::ios::binary); // 务必使用 binary 模式
    if (!file) throw std::runtime_error("Open failed: " + filename);

    // 直接获取 oneDNN 内部管理的裸指针
    void* dst_ptr = mem.get_data_handle();
    size_t size = mem.get_desc().get_size();

    // 直接读取磁盘数据到目标地址，跳过 std::vector 中转
    file.read(static_cast<char*>(dst_ptr), size);
}

void print_scratchpad_memory(primitive_desc &pd, std::string str) {
    std::cout << "Size of scratchpad of " << str << ": " << pd.scratchpad_desc().get_size() << std::endl;
    std::cout << "Size of workspace of " << str << ": " << pd.workspace_desc().get_size() << std::endl;
}