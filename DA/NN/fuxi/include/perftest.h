#ifndef PERFTEST_H
#define PERFTEST_H

#include <iostream>
#include <vector>
#include <string>
#include <unordered_map>
#include <iomanip>
#include <cmath>
#include <numeric>
#include <algorithm>
// #include <mpi.h>
using namespace std;

#define PROC_COUNT 16
#define LAYER_COUNT 30
#define THREAD_COUNT 36

#include <iostream>
#include <vector>
#include <string>
#include <unordered_map>
#include <cmath>
#include <iomanip>
#include <algorithm>

using namespace std;

#include <iostream>
#include <vector>
#include <string>
#include <unordered_map>
#include <cmath>
#include <iomanip>
#include <numeric> // std::accumulate
#include <algorithm>

using namespace std;

// 核心存储：所有 tag 的数据都存在 vector 中
static unordered_map<string, vector<double>> time_records;

// 记录函数重载 - 统一调用 push_back
void record_time(string tag, double time);

void print_perf_stats();

void record_memory_usage(string tag);

#include <mpi.h>
#include <numeric>
#include <vector>
#include <string>
#include <unordered_map>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>

void print_global_perf_stats();

#endif