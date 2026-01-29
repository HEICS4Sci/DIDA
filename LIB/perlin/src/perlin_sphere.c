#define _POSIX_C_SOURCE 200112L
#include "noise.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

void generate_noise_ensemble(
    float* output,      // 输出数组
    int num_lat,        // 纬度格点数
    int num_lon,        // 经度格点数
    int octaves,        // 倍频数
    float persistence,  // 持续性
    int base_seed,      // 
    float stretch,      // 对应python的radius
    int roll_move       // 经度平移量
) {

    float d_lat = 180.0f / (float)num_lat;
    float d_lon = 360.0f / (float)num_lon;

    int total_grid = num_lat * num_lon;
    float* temp_layer = (float*)malloc(total_grid * sizeof(float));

    // 1.计算噪声场
    for (int i = 0; i < num_lat; i++){
        float lat_val = -90.0f + i * d_lat;
        float lat_rad = lat_val * (M_PI / 180.0f);

        for (int j = 0; j < num_lon; j++) {
            float lon_val = -180.0f + j * d_lon;
            float lon_rad = lon_val * (M_PI / 180.0f);

            // 坐标变换
            float x = stretch * cosf(lat_rad) * cosf(lon_rad);
            float y = stretch * cosf(lat_rad) * sinf(lon_rad);
            float z = stretch * sinf(lat_rad);
            
            // 生成原始噪声
            //float freq = 2.0f;
            temp_layer[i * num_lon + j] = fbm_noise3(x, y, z, octaves, persistence, base_seed);
        }
    }
    
    // 2.归一化
    double sum = 0, sq_sum = 0;
    for (int i = 0; i < total_grid; i++) {
        sum += temp_layer[i];
        sq_sum += (double)temp_layer[i] * temp_layer[i];
    }
    float mu = (float)(sum / total_grid);
    float sigma = sqrtf((float)(sq_sum / total_grid - (mu * mu)));

    // 3. 应用归一化并进行随机平移 (Roll) 写入最终输出
    for (int i = 0; i < num_lat; i++) {
        for (int j = 0; j < num_lon; j++) {
            float val = (temp_layer[i * num_lon + j] - mu) / sigma;

            int target_j = (j + roll_move) % num_lon;
            output[i * num_lon + target_j] = val;
        }
    }
    free(temp_layer);
}

void generate_members_ (
    float* input_field,     // 初始场 [num_lev, num_lon, nun_lat]
    float* std_field,       // 标准差场 [num_lev, num_lon, nun_lat]
    float* output_bundles,  // 最终集合 [num_members, num_lev, num_lon, nun_lat]
    int num_members,        // 成员数
    int num_lev,            // 层数
    int num_lon,            // 经度格点数
    int num_lat,            // 纬度格点数
    int octaves,            // 倍频数 octave = 3
    float persistence,      // 持续性 0.5
    float amplitude,        // python中的a = 0.2
    float stretch,
    int task_id
)
{
    int grid_per_lev = num_lat * num_lon;
    int grid_per_member = num_lev * grid_per_lev;

    float* temp_noise = (float*)malloc(grid_per_lev * sizeof(float));

    unsigned int rng_state = (unsigned int)task_id;

    for(int m = 0; m < num_members; m++){
        for(int l = 0; l < num_lev; l++){
            int noise_seed = rand_r(&rng_state) % 257;

            int roll_move = rand_r(&rng_state) % (num_lon + 1);
            
            // 调用生成函数
            generate_noise_ensemble(
                temp_noise, 
                num_lat, num_lon, 
                octaves, persistence, 
                noise_seed, 
                stretch, roll_move
            );
            
            // 应用物理缩放与叠加
            for (int i = 0; i < grid_per_lev; i++) {
                int out_idx = m * grid_per_member + l * grid_per_lev + i;
                int in_idx = l * grid_per_lev + i;
                output_bundles[out_idx] = input_field[in_idx] + 
                                         (temp_noise[i] * std_field[in_idx] * amplitude);
            }
        }
    }
    free(temp_noise);
}
