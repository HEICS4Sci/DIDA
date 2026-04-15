#include "fuxi_api.h"
#include <iostream>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <chrono>
#include <numa.h>
#include <mpi.h> // 1. 引入 MPI 头文件

int main(int argc, char* argv[]) {
    // 2. 初始化 MPI 环境
    MPI_Init(&argc, &argv);
    int world_rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);

    if (world_rank == 0) std::cout << "Starting init..." << std::endl;
    int cpu = sched_getcpu();
    int node = numa_node_of_cpu(cpu);
    std::string precision = "bf16";

    auto start = std::chrono::high_resolution_clock::now();
    auto bundle = fuxi_init("/home/share/zhouyongxiao/eapp_data/fuxi-shy/data/" + std::to_string(node), precision);
    
    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double, std::milli> elapsed = end - start;
    
    if (world_rank == 0) {
        std::cout << "Finished init..." << std::endl;
        std::cout << "Init time lapse: " << elapsed.count() << "ms" << std::endl;
    }

    size_t size = 70 * 1801 * 3600 * 4;
    std::vector<char> input(size);


    // 每个进程根据自己的 NUMA 节点读取数据
    std::ifstream file("/home/share/zhouyongxiao/eapp_data/fuxi-shy/data/" + std::to_string(node) + "/data/fp32_input.bin", std::ios::binary);
    if (file) {
        file.read(input.data(), size);
    }

    // 3. 在 Starting run 之前加入 Barrier 同步
    // 这样可以消除不同进程初始化速度不一带来的干扰，确保测试的是纯粹的并行推理性能
    
    const int NUM_RUNS = 1;
    for (int i = 0; i < NUM_RUNS; i++) {
        
        MPI_Barrier(MPI_COMM_WORLD);

        if (world_rank == 0) std::cout << "Starting run..." << std::endl;
        
        start = std::chrono::high_resolution_clock::now();
        fuxi_run(bundle, "20240912T00", i, input.data(), input.data());
        end = std::chrono::high_resolution_clock::now();
        
        elapsed = end - start;
        record_time("Run time", elapsed.count());
        if (world_rank == 0) {
            std::cout << "Finished run..." << std::endl;
            std::cout << "Run time lapse: " << elapsed.count() << "ms" << std::endl;
        }

        // 仅示例：可能需要根据 rank 保存不同的输出，避免写冲突
        if (world_rank == 0) {
            std::ofstream output_f("/home/share/zhouyongxiao/eapp_data/fuxi-shy/test_output_new/output_" + std::to_string(i) + "_" + precision + ".bin", std::ios::binary);
            output_f.write(input.data(), size);
            // print_perf_stats();
        }

    }

    MPI_Barrier(MPI_COMM_WORLD);
    print_global_perf_stats();

    // 4. 清理 MPI 环境
    MPI_Finalize();
    return 0;
}