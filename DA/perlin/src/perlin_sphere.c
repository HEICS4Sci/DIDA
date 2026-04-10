#define _POSIX_C_SOURCE 200112L

/*
 * 本文件内性能采样（纳秒分辨率，CLOCK_MONOTONIC）：
 *   编译时 -DPERLIN_SPHERE_PROFILE=1，或把下面默认改为 1。
 * 打印目标可用 PERLIN_SPHERE_PROFILE_PRINT 覆盖（默认 fprintf(stderr, ...)）。
 */
#define PERLIN_SPHERE_PROFILE 0

#ifndef PERLIN_SPHERE_PROFILE
#define PERLIN_SPHERE_PROFILE 0
#endif

#if PERLIN_SPHERE_PROFILE
#include <time.h>
#ifndef PERLIN_SPHERE_PROFILE_PRINT
#define PERLIN_SPHERE_PROFILE_PRINT(...) fprintf(stderr, __VA_ARGS__)
#endif
static double perlin_ts_diff_sec(const struct timespec *a, const struct timespec *b)
{
    return (double)(b->tv_sec - a->tv_sec) + 1e-9 * (double)(b->tv_nsec - a->tv_nsec);
}
#define PERLIN_PROFILE_NOW(tp) (void)clock_gettime(CLOCK_MONOTONIC, (tp))
#else
#define PERLIN_PROFILE_NOW(tp) ((void)0)
#endif

#include "noise.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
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

#if PERLIN_SPHERE_PROFILE
    struct timespec t0, t1, t2, t3, t_end;
    PERLIN_PROFILE_NOW(&t0);
#endif

    // 1.计算噪声场（libm: cosf/sinf；fbm_noise3 内含 floorf/fmodf 等）
#if PERLIN_SPHERE_PROFILE
    PERLIN_PROFILE_NOW(&t1);
#endif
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
#if PERLIN_SPHERE_PROFILE
    PERLIN_PROFILE_NOW(&t2);
#endif
    
    // 2.归一化（libm: sqrtf）
    double sum = 0, sq_sum = 0;
    for (int i = 0; i < total_grid; i++) {
        sum += temp_layer[i];
        sq_sum += (double)temp_layer[i] * temp_layer[i];
    }
    float mu = (float)(sum / total_grid);
    float sigma = sqrtf((float)(sq_sum / total_grid - (mu * mu)));
#if PERLIN_SPHERE_PROFILE
    PERLIN_PROFILE_NOW(&t3);
#endif

    // 3. 应用归一化并进行随机平移 (Roll) 写入最终输出（纯算术，无 libm）
    for (int i = 0; i < num_lat; i++) {
        for (int j = 0; j < num_lon; j++) {
            float val = (temp_layer[i * num_lon + j] - mu) / sigma;

            int target_j = (j + roll_move) % num_lon;
            output[i * num_lon + target_j] = val;
        }
    }
    free(temp_layer);

#if PERLIN_SPHERE_PROFILE
    PERLIN_PROFILE_NOW(&t_end);
    {
        double s_inner = perlin_ts_diff_sec(&t1, &t2);
        double s_norm  = perlin_ts_diff_sec(&t2, &t3);
        double s_roll  = perlin_ts_diff_sec(&t3, &t_end);
        double s_all   = perlin_ts_diff_sec(&t0, &t_end);
        PERLIN_SPHERE_PROFILE_PRINT(
            "[perlin_sphere] generate_noise_ensemble: "
            "sphere_trig+fbm=%.6f ms, norm_sqrtf=%.6f ms, roll=%.6f ms, total=%.6f ms "
            "(grid %d x %d, oct=%d)\n",
            s_inner * 1e3, s_norm * 1e3, s_roll * 1e3, s_all * 1e3,
            num_lat, num_lon, octaves);
    }
#endif
}

void generate_members_ (
    float* input_field,     // 初始场 [num_lev, num_lon, nun_lat]
    float* std_field,       // 标准差场 [num_lev, num_lon, nun_lat]
    float* output_bundles,  // 最终集合 [num_members, num_lev, num_lon, num_lat]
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
#if PERLIN_SPHERE_PROFILE
    struct timespec tm0, tm1;
    PERLIN_PROFILE_NOW(&tm0);
#endif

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

#if PERLIN_SPHERE_PROFILE
    PERLIN_PROFILE_NOW(&tm1);
    {
        double s = perlin_ts_diff_sec(&tm0, &tm1);
        PERLIN_SPHERE_PROFILE_PRINT(
            "[perlin_sphere] generate_members_: wall %.6f ms "
            "(members=%d lev=%d lon=%d lat=%d)\n",
            s * 1e3, num_members, num_lev, num_lon, num_lat);
    }
#endif
}
