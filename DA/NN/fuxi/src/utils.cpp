#include "utils.hpp"
#include <fstream>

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