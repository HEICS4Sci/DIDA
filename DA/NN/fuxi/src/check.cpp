#include "fuxi.h"
#include <filesystem>
#include <fstream>
#include <cmath>

namespace fs = std::filesystem;

// 辅助函数：将二进制文件读取到字节数组 (std::vector<char>)
std::vector<char> read_bin_file(const std::string& path) {
    // 以二进制模式打开，并立即定位到文件末尾以获取大小
    std::ifstream file(path, std::ios::binary | std::ios::ate);
    
    if (!file.is_open()) {
        throw std::runtime_error("无法打开文件: " + path);
    }

    std::streamsize size = file.tellg();
    file.seekg(0, std::ios::beg);

    std::vector<char> buffer(size);
    if (file.read(buffer.data(), size)) {
        return buffer;
    }
    
    return {};
}

void print_64_bytes(float *ptr) {
    unsigned int *ptr_u = reinterpret_cast<unsigned int *>(ptr);
    for (int i = 0; i < 16; i++) {
        std::cout << std::hex << ptr_u[i] << " ";
    }
    std::cout << std::endl;
}

/**
 * 比较指定路径下的同名文件
 * @param c_dir  C++ 导出的目录
 * @param py_dir PyTorch 导出的目录
 * @param filename 要比较的文件名 (例如 "decoder.layers.0.bin")
 */
bool compare_specific_bin(const std::string& c_dir, const std::string& py_dir, const std::string& filename) {
    fs::path c_full_path = fs::path(c_dir) / filename;
    fs::path py_full_path = fs::path(py_dir) / filename;

    // 1. 检查文件是否存在
    if (!fs::exists(c_full_path) || !fs::exists(py_full_path)) {
        std::cerr << "[错误] 找不到文件。检查路径: \n  " 
                  << c_full_path << "\n  " << py_full_path << std::endl;
        return false;
    }

    // 2. 快速检查：比较文件大小
    if (fs::file_size(c_full_path) != fs::file_size(py_full_path)) {
        std::cout << "[失败] " << filename << " 大小不一致！" << std::endl;
        return false;
    }

    // 3. 读取内容
    std::vector<char> c_data = read_bin_file(c_full_path.string());
    std::vector<char> py_data = read_bin_file(py_full_path.string());

    size_t count = c_data.size() / sizeof(float);
    std::cout << "Total floats: " << count << std::endl;
    float *c_data_f = reinterpret_cast<float*>(c_data.data());
    float *py_data_f = reinterpret_cast<float*>(py_data.data());

    float max_diff = 0.f;
    float max_relative_diff = 0.f;
    bool has_diff = false;
    float c_max = -10000.f;
    float c_min = 10000.f;
    float py_max = -10000.f;
    float py_min = 10000.f;
    size_t c_maxidx = 0;
    size_t c_minidx = 0;
    size_t py_maxidx = 0;
    size_t py_minidx = 0;
    
    for (size_t i = 0; i < count; i++) {
        float c = c_data_f[i];
        float py = py_data_f[i];
        float diff = abs(c - py);
        float diff_relative = py == 0.0f ? 0 : diff / py;
        max_diff = max_diff < diff ? diff : max_diff;
        max_relative_diff = max_relative_diff < diff_relative ? diff_relative : max_relative_diff;
        if (!has_diff && diff_relative > 1e-5) {
            has_diff = true;
            std::cout << "First diff occurs at offset #" << std::hex << 4 * i << ", Value: " << *reinterpret_cast<unsigned int*>(c_data_f + i) << "(C), " << *reinterpret_cast<unsigned int*>(py_data_f + i) << "(Py)" << std::endl;
        }
        if (diff_relative > 1e5) {
            std::cout << "Big error occurs at: " << i << std::endl;
        }
        if (c > c_max) {
            c_max = c;
            c_maxidx = i;
        }
        if (c < c_min) {
            c_min = c;
            c_minidx = i;
        }
        if (py > py_max) {
            py_max = py;
            py_maxidx = i;
        }
        if (py < py_min) {
            py_min = py;
            py_minidx = i;
        }
    }
    std::cout << "Diff: " << max_diff << ", Relative diff: " << max_relative_diff << std::endl;
    std::cout << "C max idx: " << c_maxidx << ", min idx: " << c_minidx << std::endl;
    std::cout << "Py max idx: " << py_maxidx << ", min idx: " << py_minidx << std::endl;
    return true;

}

void compare_and_load(const std::string& c_path, const std::string& py_path) {
    try {
        // 1. 遍历 c_path 目录
        for (const auto& entry : fs::directory_iterator(c_path)) {
            if (entry.is_regular_file() && entry.path().extension() == ".bin") {
                
                std::string filename = entry.path().filename().string();
                fs::path target_py_file = fs::path(py_path) / filename;

                // 2. 检查 py_path 中是否存在同名文件
                if (fs::exists(target_py_file)) {
                    std::cout << "正在处理匹配的文件: " << filename << std::endl;

                    // 3. 读取两个文件
                    std::vector<char> c_data = read_bin_file(entry.path().string());
                    std::vector<char> py_data = read_bin_file(target_py_file.string());

                    // 4. 在此处进行你的逻辑处理
                    std::cout << "  C 数据大小: " << c_data.size() << " 字节" << std::endl;
                    std::cout << "  Py 数据大小: " << py_data.size() << " 字节" << std::endl;
                    
                    size_t count = c_data.size() / sizeof(float);
                    float *c_data_f = reinterpret_cast<float*>(c_data.data());
                    float *py_data_f = reinterpret_cast<float*>(py_data.data());

                    float eps = 1e-8f;
                    float max_diff = 0.f;
                    float max_relative_diff = 0.f;
                    for (int i = 0; i < count; i++) {
                        float c = c_data_f[i];
                        float py = py_data_f[i];
                        float diff = std::abs(c - py);
                        float diff_relative = diff / (std::abs(py) + eps);
                        max_diff = max_diff < diff ? diff : max_diff;
                        max_relative_diff = max_relative_diff < diff_relative ? diff_relative : max_relative_diff;
                    }
                    std::cout << "Diff: " << max_diff << ", Relative diff: " << max_relative_diff << std::endl;

                }
            }
        }
    } catch (const std::exception& e) {
        std::cerr << "发生错误: " << e.what() << std::endl;
    }
}

int main() {
    std::string c_path = "/home/songhy/fuxi_cpp/test_output";
    std::string py_path = "/home/songhy/fuxi/my-fuxi/test_output";

    std::cout << "Start!" << std::endl;

    while (true) {
        std::string line;
        std::cin >> line;
        if (line == "quit") break;
        compare_specific_bin(c_path, py_path, line);
    }

    return 0;
}