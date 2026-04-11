// #ifndef PERFTEST_H
// #define PERFTEST_H

// #include <iostream>
// #include <vector>
// #include <string>
// #include <unordered_map>
// #include <iomanip>
// #include <cmath>
// #include <numeric>
// #include <algorithm>
// // #include <mpi.h>
// using namespace std;

// class PerfTest {
//     void write_time(string tag, double time) {
//         int world_rank;
//         MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
//         write_time(world_rank, tag, time);
//     }
//     void write_time(int rank, string tag, double time) {
//         times[tag][rank] = time;
//     }
//     void print_statistics() {
//         const int total_ranks = 16;
        
//         cout << "\n" << string(80, '=') << endl;
//         cout << left << setw(20) << "Tag" 
//              << setw(12) << "Mean(s)" 
//              << setw(12) << "Std(s)" 
//              << setw(12) << "Min(s)" 
//              << setw(12) << "Max(s)" << endl;
//         cout << string(80, '-') << endl;

//         // 遍历每一个计时的标签 (例如 "Inference", "Communication")
//         for (auto const& [tag, rank_map] : times) {
//             double sum = 0.0;
//             double min_val = 1e18; // 初始化为一个极大的数
//             double max_val = -1.0;
//             vector<double> values;
//             values.reserve(total_ranks);

//             // 统计该 tag 下所有 16 个进程的数据
//             for (int r = 0; r < total_ranks; ++r) {
//                 // 如果某个 rank 缺失数据，默认补 0 或跳过（此处假设数据完整）
//                 double t = rank_map.count(r) ? rank_map.at(r) : 0.0;
                
//                 sum += t;
//                 min_val = min(min_val, t);
//                 max_val = max(max_val, t);
//                 values.push_back(t);
//             }

//             double mean = sum / total_ranks;

//             // 计算标准差 (Standard Deviation)
//             double sq_sum = 0.0;
//             for (double v : values) {
//                 sq_sum += (v - mean) * (v - mean);
//             }
//             double std_dev = sqrt(sq_sum / total_ranks);

//             // 格式化输出行
//             cout << left << setw(20) << tag 
//                  << fixed << setprecision(6) 
//                  << setw(12) << mean 
//                  << setw(12) << std_dev 
//                  << setw(12) << min_val 
//                  << setw(12) << max_val << endl;
//         }
//         cout << string(80, '=') << endl << endl;
//     }
// private:
//     unordered_map<string, unordered_map<int, double>> times;
// };

// #endif