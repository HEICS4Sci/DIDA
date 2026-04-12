#include "perftest.h"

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