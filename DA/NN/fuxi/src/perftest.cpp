#include "perftest.h"
#include <fstream>

void print_perf_stats() {
    cout << "\n" << string(105, '=') << endl;
    cout << left << setw(20) << "Tag" 
         << setw(10) << "Samples" 
         << " | " << setw(12) << "Mean" 
         << " | " << setw(12) << "StdDev" 
         << " | " << setw(12) << "Min" 
         << " | " << setw(12) << "Max" << endl;
    cout << string(105, '-') << endl;

    for (auto const& [tag, data] : time_records) {
        if (data.empty()) continue;

        size_t n = data.size();
        
        // 1. 计算 Min, Max
        auto [min_it, max_it] = minmax_element(data.begin(), data.end());
        double min_val = *min_it;
        double max_val = *max_it;

        // 2. 计算 Mean
        double sum = accumulate(data.begin(), data.end(), 0.0);
        double mean = sum / n;

        // 3. 计算 StdDev (标准差)
        double sq_sum = 0;
        for (double val : data) {
            sq_sum += (val - mean) * (val - mean);
        }
        double stdev = sqrt(sq_sum / n);

        // 4. 打印格式化输出
        cout << left << setw(20) << tag 
             << setw(10) << n 
             << " | " << fixed << setprecision(4) 
             << setw(12) << mean 
             << " | " << setw(12) << stdev 
             << " | " << setw(12) << min_val 
             << " | " << setw(12) << max_val << endl;
    }
    cout << string(105, '=') << endl;
}

void record_time(string tag, double time) {
    time_records[tag].push_back(time);
}

void print_global_perf_stats() {
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // 为了确保所有进程按相同顺序处理 tag，先提取并排序 tag
    std::vector<std::string> tags;
    if (rank == 0) {
        for (auto const& [tag, _] : time_records) tags.push_back(tag);
    }
    
    // 广播 tag 数量和内容，确保所有进程步调一致
    int tag_count = tags.size();
    MPI_Bcast(&tag_count, 1, MPI_INT, 0, MPI_COMM_WORLD);
    
    // 如果没有 tag 直接返回
    if (tag_count == 0) return;

    // 简单的同步：让所有进程都知道有哪些 tag（这里假设各进程记录的 tag 基本一致）
    // 如果 tag 不一致，此处需要更复杂的 key 交换逻辑
    
    if (rank == 0) {
        std::cout << "\n" << std::string(115, '=') << std::endl;
        std::cout << "GLOBAL PERFORMANCE STATISTICS (MPI SIZE: " << size << ")" << std::endl;
        std::cout << std::left << std::setw(20) << "Tag" 
                  << std::setw(12) << "TotalSamples" 
                  << " | " << std::setw(12) << "Avg Mean" 
                  << " | " << std::setw(12) << "Global Std" 
                  << " | " << std::setw(12) << "Global Min" 
                  << " | " << std::setw(12) << "Global Max" << std::endl;
        std::cout << std::string(115, '-') << std::endl;
    }

    // 遍历每个 tag 进行归约
    // 注意：为了简化，这里假设 rank 0 的 tags 列表涵盖了所有必要的 tag
    for (int i = 0; i < tag_count; ++i) {
        std::string tag;
        if (rank == 0) tag = tags[i];
        
        // 广播当前处理的 tag 名字（可选，主要为了让非 0 rank 能找到对应的 vector）
        // 这里简化处理：直接假设各 rank 的 map 里都有这个 tag，没有则视为 0
        int name_len = tag.size();
        MPI_Bcast(&name_len, 1, MPI_INT, 0, MPI_COMM_WORLD);
        tag.resize(name_len);
        MPI_Bcast((void*)tag.data(), name_len, MPI_CHAR, 0, MPI_COMM_WORLD);

        double local_sum = 0, local_sq_sum = 0, local_min = 1e30, local_max = -1e30;
        long long local_n = 0;

        if (time_records.count(tag)) {
            const auto& data = time_records[tag];
            local_n = data.size();
            for (double val : data) {
                local_sum += val;
                local_sq_sum += val * val;
                if (val < local_min) local_min = val;
                if (val > local_max) local_max = val;
            }
        }

        // 归约所有指标
        long long global_n = 0;
        double global_sum = 0, global_sq_sum = 0, global_min = 0, global_max = 0;

        MPI_Reduce(&local_n, &global_n, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&local_sum, &global_sum, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&local_sq_sum, &global_sq_sum, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&local_min, &global_min, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
        MPI_Reduce(&local_max, &global_max, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

        if (rank == 0 && global_n > 0) {
            double mean = global_sum / global_n;
            // 计算全局标准差：sqrt( E[X^2] - (E[X])^2 )
            double variance = (global_sq_sum / global_n) - (mean * mean);
            double stdev = std::sqrt(std::max(0.0, variance));

            std::cout << std::left << std::setw(20) << tag 
                      << std::setw(12) << global_n 
                      << " | " << std::fixed << std::setprecision(4) 
                      << std::setw(12) << mean 
                      << " | " << std::setw(12) << stdev 
                      << " | " << std::setw(12) << global_min 
                      << " | " << std::setw(12) << global_max << std::endl;
        }
    }

    if (rank == 0) std::cout << std::string(115, '=') << std::endl;
}

float get_mem_mb(const std::string& line) {
    std::stringstream ss;
    // 过滤掉非数字字符（除了空格，stringstream 会自动跳过非数字的文本部分）
    for (char c : line) {
        if (std::isdigit(c)) ss << c;
    }
    
    long long kb_val = 0;
    if (!(ss >> kb_val)) return 0.0f;

    // 转换为 MB (1024 KB = 1 MB)
    return static_cast<float>(kb_val) / 1024.0f;
}

void record_memory_usage(std::string tag) {
    std::ifstream stat_stream("/proc/self/status");
    std::string line;
    while (std::getline(stat_stream, line)) {
        // VmRSS 是物理内存占用 (Resident Set Size)
        if (line.compare(0, 5, "VmRSS") == 0) {
            record_time("Memory usage of " + tag, get_mem_mb(line));
            break;
        }
    }
}