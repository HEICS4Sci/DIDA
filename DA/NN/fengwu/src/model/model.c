#include "model.h"
#include "timing.h"
#include "memtrack.h"
#include "fengwu_mem.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "arch_config.h"
#include "fengwu_log.h"
#ifdef _OPENMP
#include <omp.h>
#endif

// Windows平台的strcasecmp兼容性
#ifdef _WIN32
#define strcasecmp _stricmp
#endif

// ==================== sgemm_ 支持（EPO 宏：encoder projection 优化） ====================
#if defined(EPO) && (defined(ARCH_920F) || defined(ARCH_X86))
extern void sgemm_(const char* transa, const char* transb,
                   const int* m, const int* n, const int* k,
                   const float* alpha, const float* a, const int* lda,
                   const float* b, const int* ldb,
                   const float* beta, float* c, const int* ldc);
#endif

// 辅助函数：生成attention mask用于shifted window attention
static void generate_attention_mask(int32_t H, int32_t W, int32_t window_h, int32_t window_w, 
                                   int32_t shift_h, int32_t shift_w, Tensor** out_mask, int32_t numa_node) {
    // 生成attention mask的步骤：
    // 1. 创建img_mask [1, H, W, 1]，用不同的数字标记不同的区域
    // 2. 对img_mask进行window_partition
    // 3. 计算attn_mask = mask_windows.unsqueeze(1) - mask_windows.unsqueeze(2)
    // 4. 将非零值设为-100.0，零值设为0.0
    
    int64_t num_h = H / window_h;
    int64_t num_w = W / window_w;
    int64_t num_windows = num_h * num_w;
    int64_t N = window_h * window_w;
    
    // 1. 创建img_mask
    int64_t img_mask_shape[] = {1, H, W, 1};
    Tensor* img_mask = tensor_create(img_mask_shape, 4, DTYPE_FP32, numa_node);
    if (!img_mask) {
        fengwu_eprintf( "ERROR: Failed to create img_mask for attention mask\n");
        *out_mask = NULL;
        return;
    }
    
    float* img_mask_data = (float*)img_mask->data;
    
    // 标记不同的区域
    // h_slices: [0:-window_h], [-window_h:-shift_h], [-shift_h:]
    // w_slices: [0:-window_w], [-window_w:-shift_w], [-shift_w:]
    int cnt = 0;
    for (int h_idx = 0; h_idx < 3; h_idx++) {
        int h_start, h_end;
        if (h_idx == 0) {
            h_start = 0;
            h_end = H - window_h;
        } else if (h_idx == 1) {
            h_start = H - window_h;
            h_end = H - shift_h;
        } else {
            h_start = H - shift_h;
            h_end = H;
        }
        
        for (int w_idx = 0; w_idx < 3; w_idx++) {
            int w_start, w_end;
            if (w_idx == 0) {
                w_start = 0;
                w_end = W - window_w;
            } else if (w_idx == 1) {
                w_start = W - window_w;
                w_end = W - shift_w;
            } else {
                w_start = W - shift_w;
                w_end = W;
            }
            
            // 标记这个区域
            for (int h = h_start; h < h_end; h++) {
                for (int w = w_start; w < w_end; w++) {
                    img_mask_data[h * W + w] = (float)cnt;
                }
            }
            cnt++;
        }
    }
    
    // 2. 对img_mask进行window_partition
    int64_t window_mask_shape[] = {num_windows, window_h, window_w, 1};
    Tensor* window_mask = tensor_create(window_mask_shape, 4, DTYPE_FP32, numa_node);
    if (!window_mask) {
        fengwu_eprintf( "ERROR: Failed to create window_mask\n");
        tensor_destroy(img_mask);
        *out_mask = NULL;
        return;
    }
    
    // 执行window_partition
    const float* img_data = (const float*)img_mask->data;
    float* win_data = (float*)window_mask->data;
    
    for (int64_t nh = 0; nh < num_h; nh++) {
        for (int64_t nw = 0; nw < num_w; nw++) {
            for (int64_t wh = 0; wh < window_h; wh++) {
                for (int64_t ww = 0; ww < window_w; ww++) {
                    int64_t h = nh * window_h + wh;
                    int64_t w = nw * window_w + ww;
                    
                    int64_t in_idx = h * W + w;
                    // 输出索引：[num_windows, window_h, window_w] -> 线性索引
                    int64_t window_idx = nh * num_w + nw;
                    int64_t pos_in_window = wh * window_w + ww;
                    int64_t out_idx = window_idx * window_h * window_w + pos_in_window;
                    
                    win_data[out_idx] = img_data[in_idx];
                }
            }
        }
    }
    
    tensor_destroy(img_mask);
    
    // 3. 计算attn_mask
    // mask_windows: [num_windows, N]，其中N = window_h * window_w
    // attn_mask: [num_windows, N, N]
    int64_t attn_mask_shape[] = {num_windows, N, N};
    Tensor* attn_mask = tensor_create(attn_mask_shape, 3, DTYPE_FP32, numa_node);
    if (!attn_mask) {
        fengwu_eprintf( "ERROR: Failed to create attn_mask\n");
        tensor_destroy(window_mask);
        *out_mask = NULL;
        return;
    }
    
    float* attn_data = (float*)attn_mask->data;
    
    // 计算 attn_mask[w, i, j] = (mask_windows[w, i] - mask_windows[w, j])
    // 然后将非零值设为-1e10（接近-inf），零值设为0.0
    for (int64_t w = 0; w < num_windows; w++) {
        for (int64_t i = 0; i < N; i++) {
            for (int64_t j = 0; j < N; j++) {
                // 从win_data中获取mask值
                float mask_i = win_data[w * N + i];
                float mask_j = win_data[w * N + j];
                float diff = mask_i - mask_j;
                
                // 非零值设为-1e10（接近-inf），零值设为0.0
                // Python使用-inf，这里使用-1e10避免数值溢出
                if (diff != 0.0f) {
                    attn_data[(w * N + i) * N + j] = -1e10f;
                } else {
                    attn_data[(w * N + i) * N + j] = 0.0f;
                }
            }
        }
    }
    
    tensor_destroy(window_mask);
    *out_mask = attn_mask;
}

// 辅助函数：生成relative position index
// 用于Swin Transformer的相对位置编码
static void generate_relative_position_index(int32_t window_h, int32_t window_w, Tensor** out_index, int32_t numa_node) {
    // relative_position_index shape: [window_h * window_w, window_h * window_w]
    int64_t N = window_h * window_w;
    int64_t shape[] = {N, N};
    *out_index = tensor_create(shape, 2, DTYPE_INT64, numa_node);
    
    if (!*out_index) {
        fengwu_eprintf( "ERROR: Failed to create relative_position_index tensor\n");
        fflush(stderr);
        return;
    }
    
    if (!(*out_index)->data) {
        fengwu_eprintf( "ERROR: relative_position_index tensor data is NULL\n");
        fflush(stderr);
        tensor_destroy(*out_index);
        *out_index = NULL;
        return;
    }
    
    int64_t* index_data = (int64_t*)(*out_index)->data;
    
    // 生成坐标网格
    // coords_h: [0, 1, ..., window_h-1]
    // coords_w: [0, 1, ..., window_w-1]
    // coords_flatten: [2, N] where N = window_h * window_w
    
    // 计算相对坐标
    // relative_coords: [N, N, 2]
    // relative_coords[i, j, 0] = coords_h[i] - coords_h[j]
    // relative_coords[i, j, 1] = coords_w[i] - coords_w[j]
    
    for (int64_t i = 0; i < N; i++) {
        int32_t hi = i / window_w;
        int32_t wi = i % window_w;
        
        for (int64_t j = 0; j < N; j++) {
            int32_t hj = j / window_w;
            int32_t wj = j % window_w;
            
            // 相对坐标
            int32_t rel_h = hi - hj;
            int32_t rel_w = wi - wj;
            
            // 偏移到非负范围: [0, 2*window_h-1] 和 [0, 2*window_w-1]
            rel_h += (window_h - 1);
            rel_w += (window_w - 1);
            
            // 转换为一维索引
            // index = rel_h * (2 * window_w - 1) + rel_w
            int64_t idx = rel_h * (2 * window_w - 1) + rel_w;
            
            // 验证索引范围
            int64_t max_idx = (2 * window_h - 1) * (2 * window_w - 1) - 1;
            if (idx < 0 || idx > max_idx) {
                fengwu_eprintf( "ERROR: Generated invalid index at [%ld,%ld]: idx=%ld, "
                        "rel_h=%d, rel_w=%d, max_idx=%ld\n",
                        i, j, idx, rel_h, rel_w, max_idx);
                fflush(stderr);
            }
            
            index_data[i * N + j] = idx;
        }
    }
}

// 辅助函数：从YAML配置文件读取模型参数
static void load_model_config(const char* config_file, FengWuModel* model) {
    // 设置默认值
    model->img_size[0] = 128;
    model->img_size[1] = 256;
    model->in_channels = 138;
    model->out_channels = 138;
    model->encoder.num_layers = 6;
    model->encoder.embed_dim = 96;
    model->lg_net.embed_dim = 1152;
    model->lg_net.num_layers = 12;
    model->decoder.num_layers = 6;
    model->decoder.embed_dim = 96;
    
    // 设置patch_size、stride、window_size的默认值
    model->patch_size[0] = 2;
    model->patch_size[1] = 2;
    model->stride[0] = 2;
    model->stride[1] = 2;
    model->decoder_kernel_size[0] = 2;
    model->decoder_kernel_size[1] = 2;
    model->decoder_stride[0] = 2;
    model->decoder_stride[1] = 2;
    model->window_size[0] = 4;
    model->window_size[1] = 4;
    
    // 设置enc_depths和enc_heads的默认值
    model->num_enc_stages = 2;
    model->enc_depths = (int32_t*)fengwu_malloc(2 * sizeof(int32_t));
    model->enc_heads = (int32_t*)fengwu_malloc(2 * sizeof(int32_t));
    if (model->enc_depths && model->enc_heads) {
        model->enc_depths[0] = 2;
        model->enc_depths[1] = 2;
        model->enc_heads[0] = 3;
        model->enc_heads[1] = 6;
    }
    
    // 设置use_rope的默认值（默认使用Swin相对位置偏置）
    model->use_rope = 0;
    
    // 设置lg_window_mode的默认值（默认使用fixed模式）
    model->lg_window_mode = 0;  // 0: fixed, 1: dynamic
    
    if (!config_file) {
        fengwu_printf("No config file provided, using default values\n");
        return;
    }
    
    FILE* fp = fopen(config_file, "r");
    if (!fp) {
        fengwu_eprintf( "WARNING: Cannot open config file %s, using default values\n", config_file);
        return;
    }
    
    char line[512];
    int in_network_params = 0;
    
    while (fgets(line, sizeof(line), fp)) {
        // 检查是否进入network_params部分
        if (strstr(line, "network_params:")) {
            in_network_params = 1;
            continue;
        }
        
        // 检查是否离开network_params部分（遇到其他顶级配置项）
        if (in_network_params && line[0] != ' ' && line[0] != '\t' && line[0] != '\0' && 
            !strstr(line, "network_params:")) {
            in_network_params = 0;
        }
        
        if (in_network_params) {
            // 解析img_size: [128, 256]
            if (strstr(line, "img_size:")) {
                sscanf(line, "%*[^[][ %d , %d ]", &model->img_size[0], &model->img_size[1]);
            }
            // 解析patch_size: [2, 2]
            else if (strstr(line, "patch_size:")) {
                sscanf(line, "%*[^[][ %d , %d ]", &model->patch_size[0], &model->patch_size[1]);
            }
            // 解析stride: [2, 2]
            else if (strstr(line, "stride:")) {
                sscanf(line, "%*[^[][ %d , %d ]", &model->stride[0], &model->stride[1]);
            }
            // 解析decoder_kernel_size: [2, 2] 或 [3, 2]
            else if (strstr(line, "decoder_kernel_size:")) {
                sscanf(line, "%*[^[][ %d , %d ]", &model->decoder_kernel_size[0], &model->decoder_kernel_size[1]);
            }
            // 解析decoder_stride: [2, 2]
            else if (strstr(line, "decoder_stride:")) {
                sscanf(line, "%*[^[][ %d , %d ]", &model->decoder_stride[0], &model->decoder_stride[1]);
            }
            // 解析window_size: [6, 12] 或 4
            else if (strstr(line, "window_size:")) {
                if (strchr(line, '[')) {
                    sscanf(line, "%*[^[][ %d , %d ]", &model->window_size[0], &model->window_size[1]);
                } else {
                    int ws;
                    sscanf(line, "%*[^:]:%d", &ws);
                    model->window_size[0] = ws;
                    model->window_size[1] = ws;
                }
            }
            // 解析in_chans: 138
            else if (strstr(line, "in_chans:")) {
                sscanf(line, "%*[^:]:%d", &model->in_channels);
            }
            // 解析out_chans: 138
            else if (strstr(line, "out_chans:")) {
                sscanf(line, "%*[^:]:%d", &model->out_channels);
            }
            // 解析enc_dim: 96
            else if (strstr(line, "enc_dim:")) {
                sscanf(line, "%*[^:]:%d", &model->encoder.embed_dim);
            }
            // 解析embed_dim: 1152
            else if (strstr(line, "embed_dim:")) {
                sscanf(line, "%*[^:]:%d", &model->lg_net.embed_dim);
            }
            // 解析enc_depths: [2, 2] 或 [2, 2, 2]
            else if (strstr(line, "enc_depths:")) {
                char* p = strchr(line, '[');
                if (p) {
                    // 先计算数组长度
                    int count = 1;
                    char* temp = p;
                    while (*temp && *temp != ']') {
                        if (*temp == ',') count++;
                        temp++;
                    }
                    model->num_enc_stages = count;
                    
                    // 释放旧的数组并分配新的
                    if (model->enc_depths) fengwu_free(model->enc_depths);
                    model->enc_depths = (int32_t*)fengwu_malloc(count * sizeof(int32_t));
                    
                    // 解析每个值
                    p++; // 跳过 '['
                    for (int i = 0; i < count; i++) {
                        sscanf(p, "%d", &model->enc_depths[i]);
                        p = strchr(p, ',');
                        if (p) p++; // 跳过 ','
                        else break;
                    }
                }
            }
            // 解析enc_heads: [3, 6] 或 [3, 6, 6]
            else if (strstr(line, "enc_heads:")) {
                char* p = strchr(line, '[');
                if (p) {
                    int count = 1;
                    char* temp = p;
                    while (*temp && *temp != ']') {
                        if (*temp == ',') count++;
                        temp++;
                    }
                    
                    // 释放旧的数组并分配新的
                    if (model->enc_heads) fengwu_free(model->enc_heads);
                    model->enc_heads = (int32_t*)fengwu_malloc(count * sizeof(int32_t));
                    
                    p++;
                    for (int i = 0; i < count; i++) {
                        sscanf(p, "%d", &model->enc_heads[i]);
                        p = strchr(p, ',');
                        if (p) p++;
                        else break;
                    }
                }
            }
            // 解析use_rope: True/False
            else if (strstr(line, "use_rope:")) {
                char value[32];
                if (sscanf(line, "%*[^:]:%s", value) == 1) {
                    // 支持 True/true/1 或 False/false/0
                    if (strcasecmp(value, "true") == 0 || strcmp(value, "1") == 0) {
                        model->use_rope = 1;
                    } else if (strcasecmp(value, "false") == 0 || strcmp(value, "0") == 0) {
                        model->use_rope = 0;
                    }
                }
            }
            // 解析lg_window_mode: "dynamic" 或 "fixed"
            else if (strstr(line, "lg_window_mode:")) {
                char value[32];
                if (sscanf(line, "%*[^:]:%s", value) == 1) {
                    // 移除引号
                    char* start = strchr(value, '"');
                    if (start) start++;
                    else start = value;
                    
                    char* end = strchr(start, '"');
                    if (end) *end = '\0';
                    
                    if (strcasecmp(start, "dynamic") == 0) {
                        model->lg_window_mode = 1;  // dynamic mode
                    } else if (strcasecmp(start, "fixed") == 0) {
                        model->lg_window_mode = 0;  // fixed mode
                    }
                }
            }
        }
    }
    
    fclose(fp);
    // 计算并打印预期的encoder输出尺寸
    int downsample_factor = 1 << model->num_enc_stages;  // 2^num_enc_stages
    int enc_H = model->img_size[0] / downsample_factor;
    int enc_W = model->img_size[1] / downsample_factor;
}

// 模型创建 - 完整实现
FengWuModel* model_create(const char* config_file, int32_t numa_node) {
    FengWuModel* model = (FengWuModel*)fengwu_malloc(sizeof(FengWuModel));
    if (!model) return NULL;
    
    memset(model, 0, sizeof(FengWuModel));
    model->numa_node = numa_node;
    
    // 从配置文件读取模型参数
    load_model_config(config_file, model);
    
    // 分配归一化参数
    model->mean = (float*)fengwu_malloc(model->in_channels * sizeof(float));
    model->std = (float*)fengwu_malloc(model->in_channels * sizeof(float));
    
    if (!model->mean || !model->std) {
        fengwu_printf("Failed to allocate mean/std arrays\n");
        model_destroy(model);
        return NULL;
    }
    
    // 初始化mean和std为默认值
    for (int i = 0; i < model->in_channels; i++) {
        model->mean[i] = 0.0f;
        model->std[i] = 1.0f;
    }
    
    // 初始化encoder结构
    // 动态计算 encoder.proj 的输入输出维度
    // proj_in = embed_dim * num_encoders * 2^(num_enc_stages - 1)
    // proj_out = lg_net.embed_dim
    int32_t encoder_out_dim = model->encoder.embed_dim * (1 << (model->num_enc_stages - 1));
    int32_t num_encoders = 6;
    int64_t proj_in_dim = num_encoders * encoder_out_dim;
    int64_t proj_out_dim = model->lg_net.embed_dim;
    
    int64_t proj_weight_shape[] = {proj_out_dim, proj_in_dim};
    int64_t proj_bias_shape[] = {proj_out_dim};
    model->encoder.proj_weight = tensor_create(proj_weight_shape, 2, DTYPE_FP32, model->numa_node);
    model->encoder.proj_bias = tensor_create(proj_bias_shape, 1, DTYPE_FP32, model->numa_node);
    
    if (model->encoder.proj_weight && model->encoder.proj_bias) {
        // 初始化为小随机值（Xavier初始化）
        float* proj_w = (float*)model->encoder.proj_weight->data;
        float* proj_b = (float*)model->encoder.proj_bias->data;
        float scale = sqrtf(2.0f / (proj_in_dim + proj_out_dim));
        for (int64_t i = 0; i < proj_out_dim * proj_in_dim; i++) {
            proj_w[i] = ((float)rand() / RAND_MAX - 0.5f) * 2.0f * scale;
        }
        for (int64_t i = 0; i < proj_out_dim; i++) {
            proj_b[i] = 0.0f;
        }
    }
    
    // 初始化 encoder 的动态配置字段
    model->encoder.num_enc_stages = model->num_enc_stages;
    model->encoder.enc_depths = model->enc_depths;
    model->encoder.enc_heads = model->enc_heads;
    model->encoder.lg_net_embed_dim = model->lg_net.embed_dim;
    
    // 分配encoder layers
    model->encoder.layers = (TransformerEncoderLayer*)fengwu_calloc(model->encoder.num_layers, sizeof(TransformerEncoderLayer));
    if (!model->encoder.layers) {
        fengwu_printf("Failed to allocate encoder layers\n");
        model_destroy(model);
        return NULL;
    }
    
    // 初始化每个encoder layer
    // 动态计算总block数量
    int32_t total_blocks_per_encoder = 0;
    for (int s = 0; s < model->num_enc_stages; s++) {
        total_blocks_per_encoder += model->enc_depths[s];
    }
    
    for (int i = 0; i < model->encoder.num_layers; i++) {
        TransformerEncoderLayer* layer = &model->encoder.layers[i];
        layer->depth = total_blocks_per_encoder;  
        
        // 初始化patch_embed参数
        layer->patch_embed.patch_size[0] = model->patch_size[0];
        layer->patch_embed.patch_size[1] = model->patch_size[1];
        layer->patch_embed.stride[0] = model->stride[0];
        layer->patch_embed.stride[1] = model->stride[1];
        layer->patch_embed.embed_dim = model->encoder.embed_dim;
        layer->patch_embed.weight = NULL;
        layer->patch_embed.bias = NULL;
        
        // 动态创建downsample layers (num_enc_stages - 1个)
        for (int s = 0; s < model->num_enc_stages - 1; s++) {
            int32_t stage_dim = model->encoder.embed_dim * (1 << s);  // 96, 192, 384, ...
            layer->downsample[s].dim = stage_dim;
            
            // PyTorch Linear权重shape: [out_features, in_features] = [2*C, 4*C]
            int32_t down_out = stage_dim * 2;
            int32_t down_in = stage_dim * 4;
            int64_t downsample_weight_shape[] = {down_out, down_in};
            layer->downsample[s].reduction_weight = tensor_create(downsample_weight_shape, 2, DTYPE_FP32, model->numa_node);
            layer->downsample[s].reduction_weight_T = NULL;
            
            if (layer->downsample[s].reduction_weight) {
                float* weight = (float*)layer->downsample[s].reduction_weight->data;
                float scale = sqrtf(2.0f / (down_in + down_out));
                for (int k = 0; k < down_out * down_in; k++) {
                    weight[k] = ((float)rand() / RAND_MAX - 0.5f) * 2.0f * scale;
                }
            }
            
            // 为downsample创建norm参数
            int64_t downsample_norm_shape[] = {down_in};  // 4*C for patch merging
            layer->downsample[s].norm_gamma = tensor_create(downsample_norm_shape, 1, DTYPE_FP32, model->numa_node);
            layer->downsample[s].norm_beta = tensor_create(downsample_norm_shape, 1, DTYPE_FP32, model->numa_node);
            
            if (layer->downsample[s].norm_gamma && layer->downsample[s].norm_beta) {
                float* gamma = (float*)layer->downsample[s].norm_gamma->data;
                float* beta = (float*)layer->downsample[s].norm_beta->data;
                for (int k = 0; k < down_in; k++) {
                    gamma[k] = 1.0f;
                    beta[k] = 0.0f;
                }
            }
        }
        
        // 清空未使用的downsample slots
        for (int s = model->num_enc_stages - 1; s < 2; s++) {
            layer->downsample[s].dim = 0;
            layer->downsample[s].reduction_weight = NULL;
            layer->downsample[s].reduction_weight_T = NULL;
            layer->downsample[s].norm_gamma = NULL;
            layer->downsample[s].norm_beta = NULL;
        }
        
        // 初始化encoder最终的norm层参数
        // num_features = embed_dim * 2^(num_enc_stages-1)
        int32_t encoder_norm_dim = model->encoder.embed_dim * (1 << (model->num_enc_stages - 1));
        int64_t encoder_norm_shape[] = {encoder_norm_dim};  
        layer->norm_gamma = tensor_create(encoder_norm_shape, 1, DTYPE_FP32, model->numa_node);
        layer->norm_beta = tensor_create(encoder_norm_shape, 1, DTYPE_FP32, model->numa_node);
        
        if (layer->norm_gamma && layer->norm_beta) {
            float* gamma = (float*)layer->norm_gamma->data;
            float* beta = (float*)layer->norm_beta->data;
            for (int k = 0; k < encoder_norm_dim; k++) {  
                gamma[k] = 1.0f;
                beta[k] = 0.0f;
            }
        }
        
        layer->blocks = (WindowAttnBlock*)fengwu_calloc(layer->depth, sizeof(WindowAttnBlock));
        if (!layer->blocks) {
            fengwu_printf("Failed to allocate encoder blocks for layer %d\n", i);
            model_destroy(model);
            return NULL;
        }
        
        // 动态初始化每个stage的blocks
        int block_idx = 0;
        for (int stage = 0; stage < model->num_enc_stages; stage++) {
            int32_t stage_dim = model->encoder.embed_dim * (1 << stage);  // 96, 192, 384, ...
            int32_t num_heads = model->enc_heads[stage];
            
            // 初始化该stage的所有blocks
            for (int b = 0; b < model->enc_depths[stage]; b++) {
                WindowAttnBlock* block = &layer->blocks[block_idx++];
                
                block->dim = stage_dim;
                block->mlp.hidden_features = stage_dim * 4;
                
                // 初始化norm参数为默认值
                int64_t norm_shape[] = {stage_dim};
                block->norm1_gamma = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
                block->norm1_beta = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
                block->norm2_gamma = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
                block->norm2_beta = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
                
                if (block->norm1_gamma && block->norm1_beta &&
                    block->norm2_gamma && block->norm2_beta) {
                    float* gamma1 = (float*)block->norm1_gamma->data;
                    float* beta1 = (float*)block->norm1_beta->data;
                    float* gamma2 = (float*)block->norm2_gamma->data;
                    float* beta2 = (float*)block->norm2_beta->data;
                    
                    for (int k = 0; k < stage_dim; k++) {
                        gamma1[k] = 1.0f;
                        beta1[k] = 0.0f;
                        gamma2[k] = 1.0f;
                        beta2[k] = 0.0f;
                    }
                }
                
                // 使用配置的window_size
                block->attn_config.window_size[0] = model->window_size[0];
                block->attn_config.window_size[1] = model->window_size[1];
                block->attn_config.num_heads = num_heads;
                block->attn_config.scale = 1.0f / sqrtf((float)(stage_dim / num_heads));
                block->attn_config.use_rope = model->use_rope;  // 从模型配置读取
                
                // RoPE模式不需要relative position index和bias table，跳过分配以节省内存
                // （1440x721 dynamic模式下stage0的relative_position_index为[16200,16200]×8B=2.1GB/block）
                if (!model->use_rope) {
                    // 生成relative position index
                    generate_relative_position_index(model->window_size[0], model->window_size[1], 
                                                    &block->relative_position_index, model->numa_node);
                    
                    if (!block->relative_position_index) {
                        fengwu_eprintf( "ERROR: Failed to generate relative_position_index for encoder layer %d block %d\n", i, block_idx-1);
                        fflush(stderr);
                        model_destroy(model);
                        return NULL;
                    }
                    
                    // 初始化relative position bias table
                    int64_t bias_table_shape[] = {
                        (2 * model->window_size[0] - 1) * (2 * model->window_size[1] - 1), 
                        num_heads
                    };
                    block->relative_position_bias_table = tensor_create(bias_table_shape, 2, DTYPE_FP32, model->numa_node);
                    
                    if (block->relative_position_bias_table) {
                        if (!block->relative_position_bias_table->data) {
                            fengwu_eprintf( "ERROR: relative_position_bias_table data is NULL for encoder layer %d block %d\n", i, block_idx-1);
                            fflush(stderr);
                            model_destroy(model);
                            return NULL;
                        }
                        
                        float* bias_table = (float*)block->relative_position_bias_table->data;
                        for (int64_t k = 0; k < bias_table_shape[0] * bias_table_shape[1]; k++) {
                            bias_table[k] = ((float)rand() / RAND_MAX - 0.5f) * 0.02f;
                        }
                    } else {
                        fengwu_eprintf( "ERROR: Failed to create relative_position_bias_table for encoder layer %d block %d\n", i, block_idx-1);
                        fflush(stderr);
                        model_destroy(model);
                        return NULL;
                    }
                } else {
                    block->relative_position_index = NULL;
                    block->relative_position_bias_table = NULL;
                }
                
                // shift_size: 偶数block为0，奇数block为window_size/2
                if (b % 2 == 0) {
                    block->attn_config.shift_size[0] = 0;
                    block->attn_config.shift_size[1] = 0;
                    block->attn_mask = NULL;
                } else {
                    block->attn_config.shift_size[0] = model->window_size[0] / 2;
                    block->attn_config.shift_size[1] = model->window_size[1] / 2;
                    
                    // 动态计算当前stage的特征图尺寸
                    // stage 0: H/2, W/2 (after patch_embed)
                    // stage 1: H/4, W/4 (after 1st PatchMerging)
                    // stage 2: H/8, W/8 (after 2nd PatchMerging)
                    int32_t enc_H = model->img_size[0] / (2 << stage);
                    int32_t enc_W = model->img_size[1] / (2 << stage);
                    generate_attention_mask(enc_H, enc_W, 
                                           model->window_size[0], model->window_size[1],
                                           model->window_size[0] / 2, model->window_size[1] / 2,
                                           &block->attn_mask, model->numa_node);
                }
            }
        }
    }
    
    // 初始化lg_net结构
    model->lg_net.num_stages = 3;
    model->lg_net.depths = (int32_t*)fengwu_malloc(3 * sizeof(int32_t));
    if (model->lg_net.depths) {
        model->lg_net.depths[0] = 4;
        model->lg_net.depths[1] = 4;
        model->lg_net.depths[2] = 4;
        // num_layers已从配置文件读取，默认为12
    }
    
    // 分配lg_net layers
    model->lg_net.layers = (WindowAttnBlock*)fengwu_calloc(model->lg_net.num_layers, sizeof(WindowAttnBlock));
    if (!model->lg_net.layers) {
        fengwu_printf("Failed to allocate lg_net layers\n");
        model_destroy(model);
        return NULL;
    }
    
    // 初始化每个lg_net block的MLP和attention配置
    int32_t lg_num_heads = 6;  // 6个heads
    int32_t lg_head_dim = model->lg_net.embed_dim / 6;  // 从配置的embed_dim计算
    
    // 计算lg_net的输入尺寸
    int downsample_factor = 1 << model->num_enc_stages;
    int32_t lg_H = model->img_size[0] / downsample_factor;
    int32_t lg_W = model->img_size[1] / downsample_factor;
    
    // 计算lg_patch_size: [stride[i] * 2^(num_enc_stages-1) for i in range(2)]
    int32_t lg_patch_size_h = model->stride[0] * (1 << (model->num_enc_stages - 1));
    int32_t lg_patch_size_w = model->stride[1] * (1 << (model->num_enc_stages - 1));
    
    // Stage 0使用全局attention: window_size = [img_size[0]//lg_patch_size[0], img_size[1]//lg_patch_size[1]]
    int32_t stage0_window_h = model->img_size[0] / lg_patch_size_h;
    int32_t stage0_window_w = model->img_size[1] / lg_patch_size_w;

    for (int i = 0; i < model->lg_net.num_layers; i++) {
        model->lg_net.layers[i].dim = model->lg_net.embed_dim;
        model->lg_net.layers[i].mlp.hidden_features = model->lg_net.embed_dim * 4;
        
        // 初始化norm参数为默认值
        int64_t norm_shape[] = {model->lg_net.embed_dim};
        model->lg_net.layers[i].norm1_gamma = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
        model->lg_net.layers[i].norm1_beta = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
        model->lg_net.layers[i].norm2_gamma = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
        model->lg_net.layers[i].norm2_beta = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
        
        if (model->lg_net.layers[i].norm1_gamma && model->lg_net.layers[i].norm1_beta &&
            model->lg_net.layers[i].norm2_gamma && model->lg_net.layers[i].norm2_beta) {
            // 初始化gamma为1.0，beta为0.0
            float* gamma1 = (float*)model->lg_net.layers[i].norm1_gamma->data;
            float* beta1 = (float*)model->lg_net.layers[i].norm1_beta->data;
            float* gamma2 = (float*)model->lg_net.layers[i].norm2_gamma->data;
            float* beta2 = (float*)model->lg_net.layers[i].norm2_beta->data;
            
            for (int k = 0; k < model->lg_net.embed_dim; k++) {
                gamma1[k] = 1.0f;
                beta1[k] = 0.0f;
                gamma2[k] = 1.0f;
                beta2[k] = 0.0f;
            }
        }
        
        // 确定当前layer属于哪个stage
        int stage_idx = 0;
        int layer_in_stage = i;
        int cumulative = 0;
        for (int s = 0; s < model->lg_net.num_stages; s++) {
            if (i < cumulative + model->lg_net.depths[s]) {
                stage_idx = s;
                layer_in_stage = i - cumulative;
                break;
            }
            cumulative += model->lg_net.depths[s];
        }
        
        // 根据lg_window_mode和stage选择window_size
        int32_t current_window_h, current_window_w;
        
        if (model->lg_window_mode == 1) {
            // Dynamic mode: stage 0使用全局attention，其他stage使用局部attention
            if (stage_idx == 0) {
                // Stage 0: 全局attention
                current_window_h = stage0_window_h;
                current_window_w = stage0_window_w;
            } else {
                // Stage 1-2: 局部attention
                current_window_h = model->window_size[0];
                current_window_w = model->window_size[1];
            }
        } else {
            // Fixed mode: 所有stage使用相同的window_size
            current_window_h = model->window_size[0];
            current_window_w = model->window_size[1];
        }
        
        model->lg_net.layers[i].attn_config.window_size[0] = current_window_h;
        model->lg_net.layers[i].attn_config.window_size[1] = current_window_w;
        
        model->lg_net.layers[i].attn_config.num_heads = lg_num_heads;  // 6个heads
        model->lg_net.layers[i].attn_config.scale = 1.0f / sqrtf((float)lg_head_dim);  // 1/sqrt(192)
        model->lg_net.layers[i].attn_config.use_rope = model->use_rope;  // 从模型配置读取
        
        // RoPE模式不需要relative position index和bias table，跳过分配以节省内存
        // （1440x721 dynamic模式下stage0: window=[90,180], N=16200,
        //   relative_position_index=[16200,16200]×8B=2.1GB/block, 4 blocks=8.4GB）
        if (!model->use_rope) {
            // 生成relative position index
            generate_relative_position_index(current_window_h, current_window_w, 
                                            &model->lg_net.layers[i].relative_position_index, model->numa_node);
            
            // 初始化relative position bias table
            // bias_table shape: [(2*Wh-1) * (2*Ww-1), num_heads]
            int64_t bias_table_shape[] = {
                (2 * current_window_h - 1) * (2 * current_window_w - 1), 
                lg_num_heads
            };
            model->lg_net.layers[i].relative_position_bias_table = tensor_create(bias_table_shape, 2, DTYPE_FP32, model->numa_node);
            
            if (model->lg_net.layers[i].relative_position_bias_table) {
                // 初始化为小随机值
                float* bias_table = (float*)model->lg_net.layers[i].relative_position_bias_table->data;
                int64_t table_size = bias_table_shape[0] * bias_table_shape[1];
                for (int64_t k = 0; k < table_size; k++) {
                    bias_table[k] = ((float)rand() / RAND_MAX - 0.5f) * 0.02f;
                }
            }
        } else {
            model->lg_net.layers[i].relative_position_index = NULL;
            model->lg_net.layers[i].relative_position_bias_table = NULL;
        }
        
        // shift_size和attention mask设置
        if (model->lg_window_mode == 1) {
            // Dynamic mode: stage 0全局attention不shift，其他stage根据block位置决定
            if (stage_idx == 0) {
                // Stage 0: 全局attention，所有block都不shift
                model->lg_net.layers[i].attn_config.shift_size[0] = 0;
                model->lg_net.layers[i].attn_config.shift_size[1] = 0;
                model->lg_net.layers[i].attn_mask = NULL;
            } else {
                // Stage 1-2: 偶数block无shift，奇数block有shift
                if (layer_in_stage % 2 == 0) {
                    model->lg_net.layers[i].attn_config.shift_size[0] = 0;
                    model->lg_net.layers[i].attn_config.shift_size[1] = 0;
                    model->lg_net.layers[i].attn_mask = NULL;
                } else {
                    // shift_size = window_size / 2
                    model->lg_net.layers[i].attn_config.shift_size[0] = current_window_h / 2;
                    model->lg_net.layers[i].attn_config.shift_size[1] = current_window_w / 2;
                    
                    // 为shifted window生成attention mask
                    generate_attention_mask(lg_H, lg_W, 
                                           current_window_h, current_window_w, 
                                           current_window_h / 2, current_window_w / 2, 
                                           &model->lg_net.layers[i].attn_mask, model->numa_node);
                }
            }
        } else {
            // Fixed mode: 所有stage都根据block位置决定shift
            if (layer_in_stage % 2 == 0) {
                model->lg_net.layers[i].attn_config.shift_size[0] = 0;
                model->lg_net.layers[i].attn_config.shift_size[1] = 0;
                model->lg_net.layers[i].attn_mask = NULL;
            } else {
                // shift_size = window_size / 2
                model->lg_net.layers[i].attn_config.shift_size[0] = current_window_h / 2;
                model->lg_net.layers[i].attn_config.shift_size[1] = current_window_w / 2;
                
                // 为shifted window生成attention mask
                generate_attention_mask(lg_H, lg_W, 
                                       current_window_h, current_window_w, 
                                       current_window_h / 2, current_window_w / 2, 
                                       &model->lg_net.layers[i].attn_mask, model->numa_node);
            }
        }
    }
    
    // 初始化decoder结构
    // decoder.num_layers已从配置文件读取，默认为6
    model->decoder.num_outputs = model->decoder.num_layers;
    // decoder.embed_dim已从配置文件读取，默认为96
    
    // 初始化decoder.proj_weight
    // Python: self.proj = nn.Linear(lgnet_embed, embed_dim*2**(len(self.depths)-1)*len(self.outchans_list))
    // 对于1440x721: 1152 -> 96*2^(3-1)*6 = 96*4*6 = 2304
    // 对于128x256: 1152 -> 96*2^(2-1)*6 = 96*2*6 = 1152
    int64_t decoder_proj_out_dim = model->decoder.embed_dim * (1 << (model->decoder.num_layers - 1)) * 6;
    int64_t dec_proj_weight_shape[] = {model->lg_net.embed_dim, decoder_proj_out_dim};
    model->decoder.proj_weight = tensor_create(dec_proj_weight_shape, 2, DTYPE_FP32, model->numa_node);
    if (model->decoder.proj_weight) {
        float* weight = (float*)model->decoder.proj_weight->data;
        float scale = sqrtf(2.0f / (model->lg_net.embed_dim + decoder_proj_out_dim));
        for (int64_t k = 0; k < model->lg_net.embed_dim * decoder_proj_out_dim; k++) {
            weight[k] = ((float)rand() / RAND_MAX - 0.5f) * 2.0f * scale;
        }
    }
    
    // 初始化decoder.proj_bias: [decoder_proj_out_dim]
    int64_t dec_proj_bias_shape[] = {decoder_proj_out_dim};
    model->decoder.proj_bias = tensor_create(dec_proj_bias_shape, 1, DTYPE_FP32, model->numa_node);
    if (model->decoder.proj_bias) {
        float* bias = (float*)model->decoder.proj_bias->data;
        for (int64_t k = 0; k < decoder_proj_out_dim; k++) {
            bias[k] = 0.0f;
        }
    }
    
    // 初始化norm_up参数
    int64_t dec_norm_up_shape[] = {model->decoder.embed_dim};
    model->decoder.norm_up_gamma = tensor_create(dec_norm_up_shape, 1, DTYPE_FP32, model->numa_node);
    model->decoder.norm_up_beta = tensor_create(dec_norm_up_shape, 1, DTYPE_FP32, model->numa_node);
    if (model->decoder.norm_up_gamma && model->decoder.norm_up_beta) {
        float* gamma = (float*)model->decoder.norm_up_gamma->data;
        float* beta = (float*)model->decoder.norm_up_beta->data;
        for (int64_t k = 0; k < model->decoder.embed_dim; k++) {
            gamma[k] = 1.0f;
            beta[k] = 0.0f;
        }
    }
    
    // 分配decoder layers
    model->decoder.layers = (TransformerDecoderLayer*)fengwu_calloc(model->decoder.num_layers, sizeof(TransformerDecoderLayer));
    if (!model->decoder.layers) {
        fengwu_printf("Failed to allocate decoder layers\n");
        model_destroy(model);
        return NULL;
    }
    
    // 初始化每个decoder layer
    // PyTorch模型结构: 每个decoder有num_enc_stages个layer_up stages
    // 每个layer_up有2个blocks
    // 总共 2 * num_enc_stages 个blocks per decoder
    int32_t total_blocks_per_decoder = 2 * model->num_enc_stages;
    
    for (int i = 0; i < model->decoder.num_layers; i++) {
        TransformerDecoderLayer* layer = &model->decoder.layers[i];
        layer->depth = 2;  // Each stage has 2 blocks
        layer->blocks = (WindowAttnBlock*)fengwu_calloc(total_blocks_per_decoder, sizeof(WindowAttnBlock));
        if (!layer->blocks) {
            fengwu_printf("Failed to allocate decoder blocks for layer %d\n", i);
            model_destroy(model);
            return NULL;
        }
        
        // 初始化num_upsample：最多num_enc_stages-1个upsample（最后一个stage没有upsample）
        layer->num_upsample = (model->num_enc_stages > 1) ? (model->num_enc_stages - 1) : 0;
        
        // 分配并初始化多个upsample
        for (int stage = 0; stage < layer->num_upsample; stage++) {
            layer->upsample[stage] = (PatchExpand*)fengwu_calloc(1, sizeof(PatchExpand));
            if (layer->upsample[stage]) {
                // 计算该stage的输入通道数
                // stage 0: 192 (2*embed_dim)
                // stage 1: 96 (embed_dim)
                // stage 2: 48 (embed_dim/2)
                int32_t stage_dim = model->decoder.embed_dim * 2 / (1 << stage);  // 192, 96, 48, ...
                layer->upsample[stage]->dim = stage_dim;
                
                // 为upsample创建expand_weight: [C, 2*C]
                int64_t upsample_weight_shape[] = {stage_dim, stage_dim * 2};
                layer->upsample[stage]->expand_weight = tensor_create(upsample_weight_shape, 2, DTYPE_FP32, model->numa_node);
                
                if (layer->upsample[stage]->expand_weight) {
                    // 初始化为随机小值或Xavier初始化
                    float* weight = (float*)layer->upsample[stage]->expand_weight->data;
                    float scale = sqrtf(2.0f / (stage_dim + stage_dim * 2));
                    for (int k = 0; k < stage_dim * stage_dim * 2; k++) {
                        weight[k] = ((float)rand() / RAND_MAX - 0.5f) * 2.0f * scale;
                    }
                }
                
                // 为upsample创建norm参数
                int64_t upsample_norm_shape[] = {stage_dim};
                layer->upsample[stage]->norm_gamma = tensor_create(upsample_norm_shape, 1, DTYPE_FP32, model->numa_node);
                layer->upsample[stage]->norm_beta = tensor_create(upsample_norm_shape, 1, DTYPE_FP32, model->numa_node);
                
                if (layer->upsample[stage]->norm_gamma && layer->upsample[stage]->norm_beta) {
                    float* gamma = (float*)layer->upsample[stage]->norm_gamma->data;
                    float* beta = (float*)layer->upsample[stage]->norm_beta->data;
                    for (int k = 0; k < stage_dim; k++) {
                        gamma[k] = 1.0f;
                        beta[k] = 0.0f;
                    }
                }
            }
        }
        
        // 清空未使用的upsample指针
        for (int stage = layer->num_upsample; stage < 3; stage++) {
            layer->upsample[stage] = NULL;
        }
        
        // 初始化concat_linear_weight和concat_linear_bias
        // 权重维度需要根据decoder架构动态计算
        // Python: concat_linear = nn.Linear(2*int(embed_dim*2**(num_layers-1-i_layer)), int(embed_dim*2**(num_layers-1-i_layer)))
        // 对于128x256 (num_layers=2, embed_dim=96):
        //   i_layer=0: 2*(96*2^1) = 384 -> 192
        //   i_layer=1: 2*(96*2^0) = 192 -> 96
        // 对于1440x721 (num_layers=3, embed_dim=96):
        //   i_layer=0: 2*(96*2^2) = 768 -> 384
        //   i_layer=1: 2*(96*2^1) = 384 -> 192
        //   i_layer=2: 2*(96*2^0) = 192 -> 96
        
        // Stage 0
        int32_t stage_0_dim = model->decoder.embed_dim * (1 << (model->decoder.num_layers - 1));
        int32_t concat_in_0 = 2 * stage_0_dim;
        int32_t concat_out_0 = stage_0_dim;
        int64_t concat_weight_shape_0[] = {concat_in_0, concat_out_0};
        layer->concat_linear_weight[0] = tensor_create(concat_weight_shape_0, 2, DTYPE_FP32, model->numa_node);
        if (layer->concat_linear_weight[0]) {
            float* weight = (float*)layer->concat_linear_weight[0]->data;
            float scale = sqrtf(2.0f / (concat_in_0 + concat_out_0));
            for (int k = 0; k < concat_in_0 * concat_out_0; k++) {
                weight[k] = ((float)rand() / RAND_MAX - 0.5f) * 2.0f * scale;
            }
        }
        
        // Stage 1
        int32_t stage_1_dim = model->decoder.embed_dim * (1 << (model->decoder.num_layers - 2));
        int32_t concat_in_1 = 2 * stage_1_dim;
        int32_t concat_out_1 = stage_1_dim;
        int64_t concat_weight_shape_1[] = {concat_in_1, concat_out_1};
        layer->concat_linear_weight[1] = tensor_create(concat_weight_shape_1, 2, DTYPE_FP32, model->numa_node);
        if (layer->concat_linear_weight[1]) {
            float* weight = (float*)layer->concat_linear_weight[1]->data;
            float scale = sqrtf(2.0f / (concat_in_1 + concat_out_1));
            for (int k = 0; k < concat_in_1 * concat_out_1; k++) {
                weight[k] = ((float)rand() / RAND_MAX - 0.5f) * 2.0f * scale;
            }
        }
        
        // Stage 2 (如果有第3个stage)
        int32_t stage_2_dim = model->decoder.embed_dim * (1 << (model->decoder.num_layers - 3));
        int32_t concat_in_2 = 2 * stage_2_dim;
        int32_t concat_out_2 = stage_2_dim;
        int64_t concat_weight_shape_2[] = {concat_in_2, concat_out_2};
        layer->concat_linear_weight[2] = tensor_create(concat_weight_shape_2, 2, DTYPE_FP32, model->numa_node);
        if (layer->concat_linear_weight[2]) {
            float* weight = (float*)layer->concat_linear_weight[2]->data;
            float scale = sqrtf(2.0f / (concat_in_2 + concat_out_2));
            for (int k = 0; k < concat_in_2 * concat_out_2; k++) {
                weight[k] = ((float)rand() / RAND_MAX - 0.5f) * 2.0f * scale;
            }
        }
        
        // 初始化concat_linear_bias
        int64_t concat_bias_shape_0[] = {concat_out_0};
        layer->concat_linear_bias[0] = tensor_create(concat_bias_shape_0, 1, DTYPE_FP32, model->numa_node);
        if (layer->concat_linear_bias[0]) {
            float* bias = (float*)layer->concat_linear_bias[0]->data;
            for (int k = 0; k < concat_out_0; k++) {
                bias[k] = 0.0f;
            }
        }
        
        int64_t concat_bias_shape_1[] = {concat_out_1};
        layer->concat_linear_bias[1] = tensor_create(concat_bias_shape_1, 1, DTYPE_FP32, model->numa_node);
        if (layer->concat_linear_bias[1]) {
            float* bias = (float*)layer->concat_linear_bias[1]->data;
            for (int k = 0; k < concat_out_1; k++) {
                bias[k] = 0.0f;
            }
        }
        
        int64_t concat_bias_shape_2[] = {concat_out_2};
        layer->concat_linear_bias[2] = tensor_create(concat_bias_shape_2, 1, DTYPE_FP32, model->numa_node);
        if (layer->concat_linear_bias[2]) {
            float* bias = (float*)layer->concat_linear_bias[2]->data;
            for (int k = 0; k < concat_out_2; k++) {
                bias[k] = 0.0f;
            }
        }
        
        // 初始化norm_up参数
        int64_t norm_up_shape[] = {model->decoder.embed_dim};
        layer->norm_up_gamma = tensor_create(norm_up_shape, 1, DTYPE_FP32, model->numa_node);
        layer->norm_up_beta = tensor_create(norm_up_shape, 1, DTYPE_FP32, model->numa_node);
        
        if (layer->norm_up_gamma && layer->norm_up_beta) {
            float* gamma = (float*)layer->norm_up_gamma->data;
            float* beta = (float*)layer->norm_up_beta->data;
            for (int k = 0; k < model->decoder.embed_dim; k++) {
                gamma[k] = 1.0f;
                beta[k] = 0.0f;
            }
        }
        
        // 初始化每个block的MLP和attention配置
        // decoder结构：
        // 每个stage有2个blocks
        // stage 0: 2 blocks, dim=2*embed_dim, num_heads=6 (before upsample)
        // stage 1: 2 blocks, dim=embed_dim, num_heads=3 (after upsample)
        // stage 2: 2 blocks, dim=embed_dim/2, num_heads=? (after upsample)
        for (int j = 0; j < total_blocks_per_decoder; j++) {
            int stage = j / 2;  // 计算该block属于哪个stage
	    int stage_dim = model->decoder.embed_dim * (1 << (model->num_enc_stages - 1 - stage));
            //int stage_dim = model->decoder.embed_dim * 2 / (1 << stage);  // 192, 96, 48, ...
            //int stage_num_heads = (stage == 0) ? 6 : 3;  // stage 0有6个heads，其他stage有3个heads
            int enc_stage_idx = model->num_enc_stages - 1 - stage;
            int stage_num_heads = (enc_stage_idx >= 0 && enc_stage_idx < model->num_enc_stages) 
                                  ? model->enc_heads[enc_stage_idx] 
                                  : 3;
            layer->blocks[j].dim = stage_dim;
            layer->blocks[j].mlp.hidden_features = stage_dim * 4;
            
            // 初始化norm参数为默认值
            int64_t norm_shape[] = {stage_dim};
            layer->blocks[j].norm1_gamma = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
            layer->blocks[j].norm1_beta = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
            layer->blocks[j].norm2_gamma = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
            layer->blocks[j].norm2_beta = tensor_create(norm_shape, 1, DTYPE_FP32, model->numa_node);
            
            if (layer->blocks[j].norm1_gamma && layer->blocks[j].norm1_beta &&
                layer->blocks[j].norm2_gamma && layer->blocks[j].norm2_beta) {
                // 初始化gamma为1.0，beta为0.0
                float* gamma1 = (float*)layer->blocks[j].norm1_gamma->data;
                float* beta1 = (float*)layer->blocks[j].norm1_beta->data;
                float* gamma2 = (float*)layer->blocks[j].norm2_gamma->data;
                float* beta2 = (float*)layer->blocks[j].norm2_beta->data;
                
                for (int k = 0; k < stage_dim; k++) {
                    gamma1[k] = 1.0f;
                    beta1[k] = 0.0f;
                    gamma2[k] = 1.0f;
                    beta2[k] = 0.0f;
                }
            }
            
            // 初始化attention配置 - 使用配置的window_size
            layer->blocks[j].attn_config.window_size[0] = model->window_size[0];
            layer->blocks[j].attn_config.window_size[1] = model->window_size[1];
            layer->blocks[j].attn_config.num_heads = stage_num_heads;
            layer->blocks[j].attn_config.scale = 1.0f / sqrtf((float)(stage_dim / stage_num_heads));
            layer->blocks[j].attn_config.use_rope = model->use_rope;  // 从模型配置读取
            
            // RoPE模式不需要relative position index和bias table
            if (!model->use_rope) {
                // 生成relative position index
                generate_relative_position_index(model->window_size[0], model->window_size[1], 
                                                &layer->blocks[j].relative_position_index, model->numa_node);
                
                // 初始化relative position bias table
                int64_t bias_table_shape[] = {
                    (2 * model->window_size[0] - 1) * (2 * model->window_size[1] - 1), 
                    stage_num_heads
                };
                layer->blocks[j].relative_position_bias_table = tensor_create(bias_table_shape, 2, DTYPE_FP32, model->numa_node);
                
                if (layer->blocks[j].relative_position_bias_table) {
                    float* bias_table = (float*)layer->blocks[j].relative_position_bias_table->data;
                    for (int64_t k = 0; k < bias_table_shape[0] * bias_table_shape[1]; k++) {
                        bias_table[k] = ((float)rand() / RAND_MAX - 0.5f) * 0.02f;
                    }
                }
            } else {
                layer->blocks[j].relative_position_index = NULL;
                layer->blocks[j].relative_position_bias_table = NULL;
            }
            
            // shift_size: 偶数block为0，奇数block为window_size/2
            if (j % 2 == 0) {
                layer->blocks[j].attn_config.shift_size[0] = 0;
                layer->blocks[j].attn_config.shift_size[1] = 0;
                layer->blocks[j].attn_mask = NULL;  // 无shift，不需要mask
            } else {
                layer->blocks[j].attn_config.shift_size[0] = model->window_size[0] / 2;
                layer->blocks[j].attn_config.shift_size[1] = model->window_size[1] / 2;
                
                // 为shifted window生成attention mask
                // decoder的输入shape取决于num_enc_stages和当前stage
                // decoder输入: [B, H/(2^num_enc_stages), W/(2^num_enc_stages), C]
                // stage 0: 与decoder输入相同
                // stage 1: 上采样2倍
                // stage 2: 再上采样2倍
                int upsample_factor = 1 << stage;  // stage 0: 1, stage 1: 2, stage 2: 4
                int32_t dec_H = (model->img_size[0] / (1 << model->num_enc_stages)) * upsample_factor;
                int32_t dec_W = (model->img_size[1] / (1 << model->num_enc_stages)) * upsample_factor;
                generate_attention_mask(dec_H, dec_W, 
                                       model->window_size[0], model->window_size[1],
                                       model->window_size[0] / 2, model->window_size[1] / 2,
                                       &layer->blocks[j].attn_mask, model->numa_node);
            }
        }
    }
    
    // 分配final projection weights和biases
    model->decoder.final_proj_weights = (Tensor**)fengwu_calloc(model->decoder.num_outputs, sizeof(Tensor*));
    model->decoder.final_proj_biases = (Tensor**)fengwu_calloc(model->decoder.num_outputs, sizeof(Tensor*));
    if (!model->decoder.final_proj_weights || !model->decoder.final_proj_biases) {
        fengwu_printf("Failed to allocate final_proj_weights/biases\n");
        model_destroy(model);
        return NULL;
    }
    
    return model;
}

// 释放 WindowAttnConfig 中预计算的 RoPE 表
static void free_rope_tables(WindowAttnConfig* cfg) {
    if (cfg->rope_sin1) { fengwu_free(cfg->rope_sin1); cfg->rope_sin1 = NULL; }
    if (cfg->rope_cos1) { fengwu_free(cfg->rope_cos1); cfg->rope_cos1 = NULL; }
    if (cfg->rope_sin2) { fengwu_free(cfg->rope_sin2); cfg->rope_sin2 = NULL; }
    if (cfg->rope_cos2) { fengwu_free(cfg->rope_cos2); cfg->rope_cos2 = NULL; }
}

void model_destroy(FengWuModel* model) {
    if (!model) return;
    
#if defined(USE_FP16_GEMM)
    // 先释放 FP16 权重缓冲区
    model_free_fp16_weights(model);
#endif
    
    // 释放encoder资源
    if (model->encoder.layers) {
        for (int i = 0; i < model->encoder.num_layers; i++) {
            TransformerEncoderLayer* layer = &model->encoder.layers[i];
            
            // 释放patch embedding
            if (layer->patch_embed.weight) tensor_destroy(layer->patch_embed.weight);
            if (layer->patch_embed.bias) tensor_destroy(layer->patch_embed.bias);
            
            // 释放位置编码
            if (layer->absolute_pos_embed) tensor_destroy(layer->absolute_pos_embed);
            
            // 释放norm层
            if (layer->norm_gamma) tensor_destroy(layer->norm_gamma);
            if (layer->norm_beta) tensor_destroy(layer->norm_beta);
            
            // 释放attention blocks
            if (layer->blocks) {
                for (int j = 0; j < layer->depth; j++) {
                    WindowAttnBlock* block = &layer->blocks[j];
                    free_rope_tables(&block->attn_config);
                    if (block->norm1_gamma) tensor_destroy(block->norm1_gamma);
                    if (block->norm1_beta) tensor_destroy(block->norm1_beta);
                    if (block->qkv_weight) tensor_destroy(block->qkv_weight);
                    if (block->qkv_bias) tensor_destroy(block->qkv_bias);
                    if (block->proj_weight) tensor_destroy(block->proj_weight);
                    if (block->proj_bias) tensor_destroy(block->proj_bias);
                    if (block->relative_position_bias_table) tensor_destroy(block->relative_position_bias_table);
                    if (block->relative_position_index) tensor_destroy(block->relative_position_index);
                    if (block->attn_mask) tensor_destroy(block->attn_mask);
                    if (block->norm2_gamma) tensor_destroy(block->norm2_gamma);
                    if (block->norm2_beta) tensor_destroy(block->norm2_beta);
                    if (block->mlp.fc1_weight) tensor_destroy(block->mlp.fc1_weight);
                    if (block->mlp.fc1_weight_T) tensor_destroy(block->mlp.fc1_weight_T);
                    if (block->mlp.fc1_bias) tensor_destroy(block->mlp.fc1_bias);
                    if (block->mlp.fc2_weight) tensor_destroy(block->mlp.fc2_weight);
                    if (block->mlp.fc2_bias) tensor_destroy(block->mlp.fc2_bias);
                    if (block->mlp.fc2_weight_T) tensor_destroy(block->mlp.fc2_weight_T);
                }
                fengwu_free(layer->blocks);
            }
            
            // 释放patch merging - 使用数组
            for (int j = 0; j < 2; j++) {
                if (layer->downsample[j].reduction_weight) tensor_destroy(layer->downsample[j].reduction_weight);
                if (layer->downsample[j].reduction_weight_T) tensor_destroy(layer->downsample[j].reduction_weight_T);
                if (layer->downsample[j].norm_gamma) tensor_destroy(layer->downsample[j].norm_gamma);
                if (layer->downsample[j].norm_beta) tensor_destroy(layer->downsample[j].norm_beta);
            }
        }
        fengwu_free(model->encoder.layers);
    }
    if (model->encoder.proj_weight) tensor_destroy(model->encoder.proj_weight);
    if (model->encoder.proj_bias) tensor_destroy(model->encoder.proj_bias);
    
    // 释放lg_net资源
    if (model->lg_net.pos_embed) tensor_destroy(model->lg_net.pos_embed);
    if (model->lg_net.layers) {
        for (int i = 0; i < model->lg_net.num_layers; i++) {
            WindowAttnBlock* block = &model->lg_net.layers[i];
            free_rope_tables(&block->attn_config);
            if (block->norm1_gamma) tensor_destroy(block->norm1_gamma);
            if (block->norm1_beta) tensor_destroy(block->norm1_beta);
            if (block->qkv_weight) tensor_destroy(block->qkv_weight);
            if (block->qkv_bias) tensor_destroy(block->qkv_bias);
            if (block->proj_weight) tensor_destroy(block->proj_weight);
            if (block->proj_bias) tensor_destroy(block->proj_bias);
            if (block->relative_position_bias_table) tensor_destroy(block->relative_position_bias_table);
            if (block->relative_position_index) tensor_destroy(block->relative_position_index);
            if (block->attn_mask) tensor_destroy(block->attn_mask);
            if (block->norm2_gamma) tensor_destroy(block->norm2_gamma);
            if (block->norm2_beta) tensor_destroy(block->norm2_beta);
            if (block->mlp.fc1_weight) tensor_destroy(block->mlp.fc1_weight);
            if (block->mlp.fc1_weight_T) tensor_destroy(block->mlp.fc1_weight_T);
            if (block->mlp.fc1_bias) tensor_destroy(block->mlp.fc1_bias);
            if (block->mlp.fc2_weight) tensor_destroy(block->mlp.fc2_weight);
            if (block->mlp.fc2_bias) tensor_destroy(block->mlp.fc2_bias);
            if (block->mlp.fc2_weight_T) tensor_destroy(block->mlp.fc2_weight_T);
        }
        fengwu_free(model->lg_net.layers);
    }
    if (model->lg_net.depths) fengwu_free(model->lg_net.depths);
    
    // 释放decoder资源
    if (model->decoder.layers) {
        for (int i = 0; i < model->decoder.num_layers; i++) {
            TransformerDecoderLayer* layer = &model->decoder.layers[i];
            
            if (layer->blocks) {
                for (int j = 0; j < layer->depth; j++) {
                    WindowAttnBlock* block = &layer->blocks[j];
                    free_rope_tables(&block->attn_config);
                    if (block->norm1_gamma) tensor_destroy(block->norm1_gamma);
                    if (block->norm1_beta) tensor_destroy(block->norm1_beta);
                    if (block->qkv_weight) tensor_destroy(block->qkv_weight);
                    if (block->qkv_bias) tensor_destroy(block->qkv_bias);
                    if (block->proj_weight) tensor_destroy(block->proj_weight);
                    if (block->proj_bias) tensor_destroy(block->proj_bias);
                    if (block->relative_position_bias_table) tensor_destroy(block->relative_position_bias_table);
                    if (block->relative_position_index) tensor_destroy(block->relative_position_index);
                    if (block->attn_mask) tensor_destroy(block->attn_mask);
                    if (block->norm2_gamma) tensor_destroy(block->norm2_gamma);
                    if (block->norm2_beta) tensor_destroy(block->norm2_beta);
                    if (block->mlp.fc1_weight) tensor_destroy(block->mlp.fc1_weight);
                    if (block->mlp.fc1_weight_T) tensor_destroy(block->mlp.fc1_weight_T);
                    if (block->mlp.fc1_bias) tensor_destroy(block->mlp.fc1_bias);
                    if (block->mlp.fc2_weight) tensor_destroy(block->mlp.fc2_weight);
                    if (block->mlp.fc2_bias) tensor_destroy(block->mlp.fc2_bias);
                    if (block->mlp.fc2_weight_T) tensor_destroy(block->mlp.fc2_weight_T);
                }
                fengwu_free(layer->blocks);
            }
            
            // 释放多个upsample
            for (int stage = 0; stage < 3; stage++) {
                if (layer->upsample[stage]) {
                    if (layer->upsample[stage]->expand_weight) tensor_destroy(layer->upsample[stage]->expand_weight);
                    if (layer->upsample[stage]->norm_gamma) tensor_destroy(layer->upsample[stage]->norm_gamma);
                    if (layer->upsample[stage]->norm_beta) tensor_destroy(layer->upsample[stage]->norm_beta);
                    fengwu_free(layer->upsample[stage]);
                }
            }
            
            if (layer->concat_linear_weight[0]) tensor_destroy(layer->concat_linear_weight[0]);
            if (layer->concat_linear_bias[0]) tensor_destroy(layer->concat_linear_bias[0]);
            if (layer->concat_linear_weight[1]) tensor_destroy(layer->concat_linear_weight[1]);
            if (layer->concat_linear_bias[1]) tensor_destroy(layer->concat_linear_bias[1]);
            if (layer->concat_linear_weight[2]) tensor_destroy(layer->concat_linear_weight[2]);
            if (layer->concat_linear_bias[2]) tensor_destroy(layer->concat_linear_bias[2]);
            if (layer->norm_up_gamma) tensor_destroy(layer->norm_up_gamma);
            if (layer->norm_up_beta) tensor_destroy(layer->norm_up_beta);
        }
        fengwu_free(model->decoder.layers);
    }
    if (model->decoder.proj_weight) tensor_destroy(model->decoder.proj_weight);
    if (model->decoder.proj_bias) tensor_destroy(model->decoder.proj_bias);
    if (model->decoder.final_proj_weights) {
        for (int i = 0; i < model->decoder.num_outputs; i++) {
            if (model->decoder.final_proj_weights[i]) {
                tensor_destroy(model->decoder.final_proj_weights[i]);
            }
        }
        fengwu_free(model->decoder.final_proj_weights);
    }
    if (model->decoder.final_proj_biases) {
        for (int i = 0; i < model->decoder.num_outputs; i++) {
            if (model->decoder.final_proj_biases[i]) {
                tensor_destroy(model->decoder.final_proj_biases[i]);
            }
        }
        fengwu_free(model->decoder.final_proj_biases);
    }
    
    // 释放归一化参数
    fengwu_free(model->mean);
    fengwu_free(model->std);
    
    // 释放动态配置数组
    if (model->enc_depths) fengwu_free(model->enc_depths);
    if (model->enc_heads) fengwu_free(model->enc_heads);
    
    fengwu_free(model);
}

// 辅助函数：解析权重名称并分配到模型
// 返回1表示成功分配，0表示未找到对应位置
static int assign_weight_to_model(FengWuModel* model, const char* name, Tensor* tensor) {
    // PyTorch模型的权重命名格式示例：
    // enc.enc_list.0.patch_embed.proj.weight
    // enc.enc_list.0.layers.0.blocks.0.norm1.weight
    // enc.enc_list.0.layers.0.blocks.0.norm1.bias
    // enc.enc_list.0.layers.0.blocks.0.attn.qkv.weight
    // enc.proj.weight / enc.proj.bias
    // net.layers.0.blocks.0.norm1.weight
    // net.pos_embed
    // dec.proj.weight / dec.proj.bias
    // dec.dec_list.0.concat_back_dim.weight
    // dec.dec_list.0.layers_up.0.blocks.0.norm1.weight
    // dec.final_proj_list.0.weight / dec.final_proj_list.0.bias
    
    int idx1, idx2, idx3;
    
    // ==================== ENCODER 权重 ====================
    if (strncmp(name, "enc.enc_list.", 13) == 0) {
        // 解析: enc.enc_list.{enc_idx}.{component}
        if (sscanf(name, "enc.enc_list.%d.", &idx1) == 1) {
            if (idx1 < 0 || idx1 >= model->encoder.num_layers) return 0;
            
            TransformerEncoderLayer* layer = &model->encoder.layers[idx1];
            // 正确跳过 "enc.enc_list.{idx}."
            const char* rest = name + 13;  // 跳过 "enc.enc_list."
            while (*rest >= '0' && *rest <= '9') rest++;  // 跳过数字
            if (*rest == '.') rest++;  // 跳过点
            else return 0;  // 格式错误
            
            // Patch Embed: enc.enc_list.0.patch_embed.proj.weight
            if (strncmp(rest, "patch_embed.proj.", 17) == 0) {
                if (strstr(rest, ".weight")) {
                    layer->patch_embed.weight = tensor;
                    return 1;
                } else if (strstr(rest, ".bias")) {
                    layer->patch_embed.bias = tensor;
                    return 1;
                }
            }
            
            // Absolute position embedding: enc.enc_list.0.absolute_pos_embed
            if (strcmp(rest, "absolute_pos_embed") == 0) {
                layer->absolute_pos_embed = tensor;
                return 1;
            }
            
            // Norm layer: enc.enc_list.0.norm.weight / enc.enc_list.0.norm.bias
            if (strcmp(rest, "norm.weight") == 0) {
                layer->norm_gamma = tensor;
                return 1;
            } else if (strcmp(rest, "norm.bias") == 0) {
                layer->norm_beta = tensor;
                return 1;
            }
            
            // Layers (Swin blocks): enc.enc_list.0.layers.{layer_idx}.blocks.{block_idx}.{component}
            if (sscanf(rest, "layers.%d.blocks.%d.", &idx2, &idx3) == 2) {
                // PyTorch模型有多个layer stages，每个stage有不同数量的blocks
                // 动态计算全局block索引
                int global_block_idx = idx3;
                
                // 累加前面所有 stage 的 block 数量
                for (int s = 0; s < idx2 && s < model->num_enc_stages; s++) {
                    global_block_idx += model->enc_depths[s];
                }
                
                if (global_block_idx < 0 || global_block_idx >= layer->depth) {
                    // 如果超出范围，可能是模型结构不匹配，跳过
                    fengwu_eprintf( "WARNING: Block index out of range: layer=%d, block=%d, global=%d, depth=%d\n",
                            idx2, idx3, global_block_idx, layer->depth);
                    return 0;
                }
                
                WindowAttnBlock* block = &layer->blocks[global_block_idx];
                const char* comp = strstr(rest, "blocks.");
                if (comp) {
                    comp = strchr(comp + 7, '.');  // 跳过 "blocks.X."
                    if (comp) comp++;
                    
                    // LayerNorm1 (支持两种命名: norm1. 和 norm.)
                    if (strncmp(comp, "norm1.", 6) == 0 || strncmp(comp, "norm.", 5) == 0) {
                        if (strstr(comp, ".weight")) {
                            block->norm1_gamma = tensor;
                            return 1;
                        } else if (strstr(comp, ".bias")) {
                            block->norm1_beta = tensor;
                            return 1;
                        }
                    }
                    // Attention QKV
                    else if (strncmp(comp, "attn.qkv.", 9) == 0) {
                        if (strstr(comp, ".weight")) {
                            block->qkv_weight = tensor;
                            return 1;
                        } else if (strstr(comp, ".bias")) {
                            block->qkv_bias = tensor;
                            return 1;
                        }
                    }
                    // Attention projection
                    else if (strncmp(comp, "attn.proj.", 10) == 0) {
                        if (strstr(comp, ".weight")) {
                            block->proj_weight = tensor;
                            return 1;
                        } else if (strstr(comp, ".bias")) {
                            block->proj_bias = tensor;
                            return 1;
                        }
                    }
                    // LayerNorm2
                    else if (strncmp(comp, "norm2.", 6) == 0) {
                        if (strstr(comp, ".weight")) {
                            block->norm2_gamma = tensor;
                            return 1;
                        } else if (strstr(comp, ".bias")) {
                            block->norm2_beta = tensor;
                            return 1;
                        }
                    }
                    // MLP fc1
                    else if (strncmp(comp, "mlp.fc1.", 8) == 0) {
                        if (strstr(comp, ".weight")) {
                            block->mlp.fc1_weight = tensor;
                            return 1;
                        } else if (strstr(comp, ".bias")) {
                            block->mlp.fc1_bias = tensor;
                            return 1;
                        }
                    }
                    // MLP fc2
                    else if (strncmp(comp, "mlp.fc2.", 8) == 0) {
                        if (strstr(comp, ".weight")) {
                            block->mlp.fc2_weight = tensor;
                            return 1;
                        } else if (strstr(comp, ".bias")) {
                            block->mlp.fc2_bias = tensor;
                            return 1;
                        }
                    }
                    // Relative position bias table (Swin Transformer的相对位置编码)
                    else if (strstr(comp, "attn.relative_position_bias_table")) {
                        // RoPE模式不使用relative position bias，直接丢弃
                        if (model->use_rope) {
                            tensor_destroy(tensor);
                            return 1;
                        }
                        // 验证大小是否匹配
                        if (block->relative_position_bias_table) {
                            int64_t expected_size = block->relative_position_bias_table->size;
                            int64_t loaded_size = tensor->size;
                            
                            if (expected_size == loaded_size) {
                                // 大小匹配，替换
                                tensor_destroy(block->relative_position_bias_table);
                                block->relative_position_bias_table = tensor;
                            } else {
                                // 大小不匹配，保留初始化的tensor
                                fengwu_printf("WARNING: encoder[%d].layer[%d].block[%d] bias_table size mismatch! "
                                       "Expected %ld, got %ld. Keeping initialized tensor.\n",
                                       idx1, idx2, global_block_idx, expected_size, loaded_size);
                                tensor_destroy(tensor);
                            }
                        } else {
                            // 如果没有初始化的tensor，直接使用加载的
                            block->relative_position_bias_table = tensor;
                        }
                        return 1;
                    }
                    // Relative position index：优先从checkpoint加载，与Python完全一致，避免decoder最小值位置偏移
                    else if (strstr(comp, "attn.relative_position_index")) {
                        // RoPE模式不使用relative position index，直接丢弃
                        if (model->use_rope) {
                            tensor_destroy(tensor);
                            return 1;
                        }
                        int64_t expected_N = (int64_t)block->attn_config.window_size[0] * block->attn_config.window_size[1];
                        if (tensor->ndim == 2 && tensor->shape[0] == expected_N && tensor->shape[1] == expected_N &&
                            (tensor->dtype == DTYPE_INT64 || tensor->dtype == DTYPE_INT32)) {
                            if (block->relative_position_index)
                                tensor_destroy(block->relative_position_index);
                            if (tensor->dtype == DTYPE_INT32) {
                                // 转为INT64以匹配window_attention中的int64_t*使用
                                Tensor* idx64 = tensor_create((int64_t[]){expected_N, expected_N}, 2, DTYPE_INT64, model->numa_node);
                                if (idx64 && idx64->data) {
                                    const int32_t* src = (const int32_t*)tensor->data;
                                    int64_t* dst = (int64_t*)idx64->data;
                                    for (int64_t k = 0; k < expected_N * expected_N; k++) dst[k] = (int64_t)src[k];
                                    block->relative_position_index = idx64;
                                    tensor_destroy(tensor);
                                } else {
                                    if (idx64) tensor_destroy(idx64);
                                    tensor_destroy(tensor);
                                }
                            } else {
                                block->relative_position_index = tensor;
                            }
                            return 1;
                        }
                        tensor_destroy(tensor);
                        return 1;
                    }
                    // Attention mask (用于shifted window)
                    else if (strstr(comp, "attn_mask")) {
                        block->attn_mask = tensor;
                        return 1;
                    }
                }
            }
            
            // Downsample: enc.enc_list.0.layers.{layer_idx}.downsample.{component}
            // 动态处理 downsample 数组
            if (sscanf(rest, "layers.%d.downsample.", &idx2) == 1) {
                const char* comp = strstr(rest, "downsample.");
                if (comp) {
                    comp += 11;  // 跳过 "downsample."
                    
                    // 根据layer索引确定downsample数组索引
                    // Layer 0: 无downsample (idx2=0)
                    // Layer 1: downsample[0] (idx2=1)
                    // Layer 2: downsample[1] (idx2=2)
                    // ...
                    if (idx2 > 0 && idx2 < model->num_enc_stages) {
                        int downsample_idx = idx2 - 1;
                        PatchMerging* downsample = &layer->downsample[downsample_idx];
                        
                        if (strncmp(comp, "reduction.", 10) == 0) {
                            if (strstr(comp, ".weight")) {
                                downsample->reduction_weight = tensor;
                                return 1;
                            }
                        } else if (strncmp(comp, "norm.", 5) == 0) {
                            if (strstr(comp, ".weight")) {
                                downsample->norm_gamma = tensor;
                                return 1;
                            } else if (strstr(comp, ".bias")) {
                                downsample->norm_beta = tensor;
                                return 1;
                            }
                        }
                    } else if (idx2 >= model->num_enc_stages) {
                        fengwu_eprintf( "WARNING: Downsample layer index out of range: idx2=%d, num_enc_stages=%d\n",
                                idx2, model->num_enc_stages);
                        // 仍然接受这个权重，但不使用
                        return 1;
                    }
                }
            }
        }
    }
    
    // Encoder projection: enc.proj.weight / enc.proj.bias (注意：不在 enc_list 下)
    // 动态验证：根据模型配置计算期望的维度
    // proj_in = embed_dim * num_encoders * 2^(num_enc_stages - 1)
    // proj_out = lg_net.embed_dim
    else if (strcmp(name, "enc.proj.weight") == 0) {
        // 计算期望的输入维度
        int32_t encoder_out_dim = model->encoder.embed_dim * (1 << (model->num_enc_stages - 1));
        int32_t num_encoders = 6;  // 固定为6个encoder
        int64_t expected_in = num_encoders * encoder_out_dim;
        int64_t expected_out = model->lg_net.embed_dim;
        
        // 验证权重shape: [out_features, in_features]
        if (tensor->shape[0] == expected_out && tensor->shape[1] == expected_in) {
            model->encoder.proj_weight = tensor;
            //fengwu_printf("Loaded enc.proj.weight: [%ld, %ld]\n", tensor->shape[0], tensor->shape[1]);
            return 1;
        } else {
            fengwu_eprintf( "WARNING: enc.proj.weight shape mismatch!\n");
            fengwu_eprintf( "  Expected: [%ld, %ld] (out=%ld, in=%d*%d=%ld)\n",
                    expected_out, expected_in, expected_out, num_encoders, encoder_out_dim, expected_in);
            fengwu_eprintf( "  Got: [%ld, %ld]\n", tensor->shape[0], tensor->shape[1]);
            // 仍然加载，但发出警告
            model->encoder.proj_weight = tensor;
            return 1;
        }
    }
    else if (strcmp(name, "enc.proj.bias") == 0) {
        int64_t expected_out = model->lg_net.embed_dim;
        
        if (tensor->shape[0] == expected_out) {
            model->encoder.proj_bias = tensor;
            //fengwu_printf("Loaded enc.proj.bias: [%ld]\n", tensor->shape[0]);
            return 1;
        } else {
            fengwu_eprintf( "WARNING: enc.proj.bias shape mismatch!\n");
            fengwu_eprintf( "  Expected: [%ld]\n", expected_out);
            fengwu_eprintf( "  Got: [%ld]\n", tensor->shape[0]);
            // 仍然加载，但发出警告
            model->encoder.proj_bias = tensor;
            return 1;
        }
    }
    
    // ==================== LG NET 权重 ====================
    else if (strncmp(name, "net.", 4) == 0) {
        const char* rest = name + 4;
        
        // Position embedding: net.pos_embed
        if (strcmp(rest, "pos_embed") == 0) {
            model->lg_net.pos_embed = tensor;
            return 1;
        }
        
        // Layers: net.layers.{layer_idx}.blocks.{block_idx}.{component}
        if (sscanf(rest, "layers.%d.blocks.%d.", &idx1, &idx2) == 2) {
            // PyTorch模型: layers.X.blocks.Y
            // 每个layer有4个blocks (根据q.md分析)
            // layer 0: blocks 0-3
            // layer 1: blocks 4-7
            // layer 2: blocks 8-11
            // 计算全局block索引
            int global_block_idx = idx1 * 4 + idx2;
            
            if (global_block_idx < 0 || global_block_idx >= model->lg_net.num_layers) return 0;
            
            WindowAttnBlock* block = &model->lg_net.layers[global_block_idx];
            const char* comp = strstr(rest, "blocks.");
            if (comp) {
                comp = strchr(comp + 7, '.');
                if (comp) comp++;
                
                // 与encoder相同的组件结构
                if (strncmp(comp, "norm1.", 6) == 0 || strncmp(comp, "norm.", 5) == 0) {
                    if (strstr(comp, ".weight")) {
                        block->norm1_gamma = tensor;
                        return 1;
                    } else if (strstr(comp, ".bias")) {
                        block->norm1_beta = tensor;
                        return 1;
                    }
                }
                else if (strncmp(comp, "attn.qkv.", 9) == 0) {
                    if (strstr(comp, ".weight")) {
                        block->qkv_weight = tensor;
                        return 1;
                    } else if (strstr(comp, ".bias")) {
                        block->qkv_bias = tensor;
                        return 1;
                    }
                }
                else if (strncmp(comp, "attn.proj.", 10) == 0) {
                    if (strstr(comp, ".weight")) {
                        block->proj_weight = tensor;
                        return 1;
                    } else if (strstr(comp, ".bias")) {
                        block->proj_bias = tensor;
                        return 1;
                    }
                }
                else if (strncmp(comp, "norm2.", 6) == 0) {
                    if (strstr(comp, ".weight")) {
                        block->norm2_gamma = tensor;
                        return 1;
                    } else if (strstr(comp, ".bias")) {
                        block->norm2_beta = tensor;
                        return 1;
                    }
                }
                else if (strncmp(comp, "mlp.fc1.", 8) == 0) {
                    if (strstr(comp, ".weight")) {
                        block->mlp.fc1_weight = tensor;
                        return 1;
                    } else if (strstr(comp, ".bias")) {
                        block->mlp.fc1_bias = tensor;
                        return 1;
                    }
                }
                else if (strncmp(comp, "mlp.fc2.", 8) == 0) {
                    if (strstr(comp, ".weight")) {
                        block->mlp.fc2_weight = tensor;
                        return 1;
                    } else if (strstr(comp, ".bias")) {
                        block->mlp.fc2_bias = tensor;
                        return 1;
                    }
                }
                // Relative position bias table
                else if (strstr(comp, "attn.relative_position_bias_table")) {
                    // RoPE模式不使用relative position bias，直接丢弃
                    if (model->use_rope) {
                        tensor_destroy(tensor);
                        return 1;
                    }
                    // 验证大小是否匹配
                    if (block->relative_position_bias_table) {
                        int64_t expected_size = block->relative_position_bias_table->size;
                        int64_t loaded_size = tensor->size;
                        
                        if (expected_size == loaded_size) {
                            // 大小匹配，替换
                            tensor_destroy(block->relative_position_bias_table);
                            block->relative_position_bias_table = tensor;
                        } else {
                            // 大小不匹配，保留初始化的tensor
                            tensor_destroy(tensor);
                        }
                    } else {
                        // 如果没有初始化的tensor，直接使用加载的
                        block->relative_position_bias_table = tensor;
                    }
                    return 1;
                }
                // Relative position index：优先从checkpoint加载，与Python一致
                else if (strstr(comp, "attn.relative_position_index")) {
                    // RoPE模式不使用relative position index，直接丢弃
                    if (model->use_rope) {
                        tensor_destroy(tensor);
                        return 1;
                    }
                    WindowAttnBlock* block_lg = &model->lg_net.layers[global_block_idx];
                    int64_t expected_N = (int64_t)block_lg->attn_config.window_size[0] * block_lg->attn_config.window_size[1];
                    if (tensor->ndim == 2 && tensor->shape[0] == expected_N && tensor->shape[1] == expected_N &&
                        (tensor->dtype == DTYPE_INT64 || tensor->dtype == DTYPE_INT32)) {
                        if (block_lg->relative_position_index)
                            tensor_destroy(block_lg->relative_position_index);
                        if (tensor->dtype == DTYPE_INT32) {
                            Tensor* idx64 = tensor_create((int64_t[]){expected_N, expected_N}, 2, DTYPE_INT64, model->numa_node);
                            if (idx64 && idx64->data) {
                                const int32_t* src = (const int32_t*)tensor->data;
                                int64_t* dst = (int64_t*)idx64->data;
                                for (int64_t k = 0; k < expected_N * expected_N; k++) dst[k] = (int64_t)src[k];
                                block_lg->relative_position_index = idx64;
                                tensor_destroy(tensor);
                            } else {
                                if (idx64) tensor_destroy(idx64);
                                tensor_destroy(tensor);
                            }
                        } else {
                            block_lg->relative_position_index = tensor;
                        }
                        return 1;
                    }
                    tensor_destroy(tensor);
                    return 1;
                }
                // Attention mask
                else if (strstr(comp, "attn_mask")) {
                    block->attn_mask = tensor;
                    return 1;
                }
            }
        }
    }
    
    // ==================== DECODER 权重 ====================
    else if (strncmp(name, "dec.", 4) == 0) {
        const char* rest = name + 4;
        
        // Decoder projection: dec.proj.weight / dec.proj.bias
        if (strncmp(rest, "proj.", 5) == 0) {
            if (strstr(rest, ".weight")) {
                // ✅ PyTorch的Linear权重需要转置
                // PyTorch: [out_features, in_features] = [1152, 1152]
                // C matmul需要: [in_features, out_features] = [1152, 1152]
                if (tensor->ndim == 2) {
                    // 创建转置后的tensor
                    int64_t transposed_shape[] = {tensor->shape[1], tensor->shape[0]};
                    Tensor* transposed = tensor_create(transposed_shape, 2, tensor->dtype, tensor->numa_node);
                    
                    if (transposed) {
                        // 转置数据
                        const float* src = (const float*)tensor->data;
                        float* dst = (float*)transposed->data;
                        int64_t rows = tensor->shape[0];
                        int64_t cols = tensor->shape[1];
                        
                        for (int64_t i = 0; i < rows; i++) {
                            for (int64_t j = 0; j < cols; j++) {
                                dst[j * rows + i] = src[i * cols + j];
                            }
                        }
                        
                        model->decoder.proj_weight = transposed;
                        tensor_destroy(tensor);  // 释放原始tensor
                        return 1;
                    }
                }
                model->decoder.proj_weight = tensor;
                return 1;
            } else if (strstr(rest, ".bias")) {
                model->decoder.proj_bias = tensor;
                return 1;
            }
        }
        
        // Decoder list: dec.dec_list.{dec_idx}.{component}
        else if (sscanf(rest, "dec_list.%d.", &idx1) == 1) {
            if (idx1 < 0 || idx1 >= model->decoder.num_layers) return 0;
            
            TransformerDecoderLayer* layer = &model->decoder.layers[idx1];
            // 正确跳过 "dec_list.{idx}."
            const char* comp = rest + 9;  // 跳过 "dec_list."
            while (*comp >= '0' && *comp <= '9') comp++;
            if (*comp == '.') comp++;
            else return 0;  // 格式错误
            
            // Concat linear: dec.dec_list.0.concat_back_dim.0.weight / bias 和 .1.weight / bias 和 .2.weight / bias
            if (strncmp(comp, "concat_back_dim.", 16) == 0) {
                int concat_idx = -1;
                if (sscanf(comp, "concat_back_dim.%d.", &concat_idx) == 1) {
                    if (concat_idx >= 0 && concat_idx < 3) {
                        if (strstr(comp, ".weight")) {
                            // PyTorch的Linear权重需要转置
                            // PyTorch: [out_features, in_features]
                            // C matmul需要: [in_features, out_features]
                            if (tensor->ndim == 2) {
                                // 创建转置后的tensor
                                int64_t transposed_shape[] = {tensor->shape[1], tensor->shape[0]};
                                Tensor* transposed = tensor_create(transposed_shape, 2, tensor->dtype, tensor->numa_node);
                                
                                if (transposed) {
                                    // 转置数据
                                    const float* src = (const float*)tensor->data;
                                    float* dst = (float*)transposed->data;
                                    int64_t rows = tensor->shape[0];
                                    int64_t cols = tensor->shape[1];
                                    
                                    for (int64_t i = 0; i < rows; i++) {
                                        for (int64_t j = 0; j < cols; j++) {
                                            dst[j * rows + i] = src[i * cols + j];
                                        }
                                    }
                                    
                                    layer->concat_linear_weight[concat_idx] = transposed;
                                    tensor_destroy(tensor);  // 释放原始tensor
                                    return 1;
                                }
                            }
                            layer->concat_linear_weight[concat_idx] = tensor;
                            return 1;
                        } else if (strstr(comp, ".bias")) {
                            layer->concat_linear_bias[concat_idx] = tensor;
                            return 1;
                        }
                    }
                }
            }
            
            // Norm up layer: dec.dec_list.0.norm_up.weight / bias
            if (strncmp(comp, "norm_up.", 8) == 0) {
                if (strstr(comp, ".weight")) {
                    layer->norm_up_gamma = tensor;
                    return 1;
                } else if (strstr(comp, ".bias")) {
                    layer->norm_up_beta = tensor;
                    return 1;
                }
            }
            
            // Layers up blocks: dec.dec_list.0.layers_up.{layer_idx}.blocks.{block_idx}.{component}
            else if (sscanf(comp, "layers_up.%d.blocks.%d.", &idx2, &idx3) == 2) {
                // 计算全局block索引
                // 每个layer_up有2个blocks
                // layer_up.0: blocks 0-1
                // layer_up.1: blocks 2-3
                // layer_up.2: blocks 4-5
                int global_block_idx = idx2 * 2 + idx3;
                
                // Check against total blocks
                int total_blocks = 2 * model->num_enc_stages;  // 2 blocks per stage
                if (global_block_idx < 0 || global_block_idx >= total_blocks) return 0;
                
                WindowAttnBlock* block = &layer->blocks[global_block_idx];
                const char* block_comp = strstr(comp, "blocks.");
                if (block_comp) {
                    block_comp = strchr(block_comp + 7, '.');
                    if (block_comp) block_comp++;
                    
                    // 与encoder相同的组件结构
                    // Python中的命名有两种情况:
                    // 128x256: norm1.weight (第一个LayerNorm), norm2.weight (第二个LayerNorm)
                    // 1440x721: norm.weight (第一个LayerNorm), norm2.weight (第二个LayerNorm)
                    // C中的命名: norm1_gamma (第一个LayerNorm), norm2_gamma (第二个LayerNorm)
                    if ((strncmp(block_comp, "norm1.", 6) == 0) || 
                        (strncmp(block_comp, "norm.", 5) == 0 && strncmp(block_comp, "norm2.", 6) != 0)) {
                        // 这是 norm1.weight/norm.weight 或 norm1.bias/norm.bias (第一个LayerNorm)
                        if (strstr(block_comp, ".weight")) {
                            block->norm1_gamma = tensor;
                            return 1;
                        } else if (strstr(block_comp, ".bias")) {
                            block->norm1_beta = tensor;
                            return 1;
                        }
                    }
                    else if (strncmp(block_comp, "attn.qkv.", 9) == 0) {
                        if (strstr(block_comp, ".weight")) {
                            block->qkv_weight = tensor;
                            return 1;
                        } else if (strstr(block_comp, ".bias")) {
                            block->qkv_bias = tensor;
                            return 1;
                        }
                    }
                    else if (strncmp(block_comp, "attn.proj.", 10) == 0) {
                        if (strstr(block_comp, ".weight")) {
                            block->proj_weight = tensor;
                            return 1;
                        } else if (strstr(block_comp, ".bias")) {
                            block->proj_bias = tensor;
                            return 1;
                        }
                    }
                    else if (strncmp(block_comp, "norm2.", 6) == 0) {
                        if (strstr(block_comp, ".weight")) {
                            block->norm2_gamma = tensor;
                            return 1;
                        } else if (strstr(block_comp, ".bias")) {
                            block->norm2_beta = tensor;
                            return 1;
                        }
                    }
                    else if (strncmp(block_comp, "mlp.fc1.", 8) == 0) {
                        if (strstr(block_comp, ".weight")) {
                            block->mlp.fc1_weight = tensor;
                            return 1;
                        } else if (strstr(block_comp, ".bias")) {
                            block->mlp.fc1_bias = tensor;
                            return 1;
                        }
                    }
                    else if (strncmp(block_comp, "mlp.fc2.", 8) == 0) {
                        if (strstr(block_comp, ".weight")) {
                            block->mlp.fc2_weight = tensor;
                            return 1;
                        } else if (strstr(block_comp, ".bias")) {
                            block->mlp.fc2_bias = tensor;
                            return 1;
                        }
                    }
                    // Relative position bias table
                    else if (strstr(block_comp, "attn.relative_position_bias_table")) {
                        // RoPE模式不使用relative position bias，直接丢弃
                        if (model->use_rope) {
                            tensor_destroy(tensor);
                            return 1;
                        }
                        // 验证大小是否匹配
                        if (block->relative_position_bias_table) {
                            int64_t expected_size = block->relative_position_bias_table->size;
                            int64_t loaded_size = tensor->size;
                            
                            if (expected_size == loaded_size) {
                                // 大小匹配，替换
                                tensor_destroy(block->relative_position_bias_table);
                                block->relative_position_bias_table = tensor;
                            } else {
                                // 大小不匹配，保留初始化的tensor
                                fengwu_printf("WARNING: decoder[%d].layer_up[%d].block[%d] bias_table size mismatch! "
                                       "Expected %ld, got %ld. Keeping initialized tensor.\n",
                                       idx1, idx2, global_block_idx, expected_size, loaded_size);
                                tensor_destroy(tensor);
                            }
                        } else {
                            // 如果没有初始化的tensor，直接使用加载的
                            block->relative_position_bias_table = tensor;
                        }
                        return 1;
                    }
                    // Relative position index：优先从checkpoint加载，与Python一致
                    else if (strstr(block_comp, "attn.relative_position_index")) {
                        // RoPE模式不使用relative position index，直接丢弃
                        if (model->use_rope) {
                            tensor_destroy(tensor);
                            return 1;
                        }
                        int64_t expected_N = (int64_t)block->attn_config.window_size[0] * block->attn_config.window_size[1];
                        if (tensor->ndim == 2 && tensor->shape[0] == expected_N && tensor->shape[1] == expected_N &&
                            (tensor->dtype == DTYPE_INT64 || tensor->dtype == DTYPE_INT32)) {
                            if (block->relative_position_index)
                                tensor_destroy(block->relative_position_index);
                            if (tensor->dtype == DTYPE_INT32) {
                                Tensor* idx64 = tensor_create((int64_t[]){expected_N, expected_N}, 2, DTYPE_INT64, model->numa_node);
                                if (idx64 && idx64->data) {
                                    const int32_t* src = (const int32_t*)tensor->data;
                                    int64_t* dst = (int64_t*)idx64->data;
                                    for (int64_t k = 0; k < expected_N * expected_N; k++) dst[k] = (int64_t)src[k];
                                    block->relative_position_index = idx64;
                                    tensor_destroy(tensor);
                                } else {
                                    if (idx64) tensor_destroy(idx64);
                                    tensor_destroy(tensor);
                                }
                            } else {
                                block->relative_position_index = tensor;
                            }
                            return 1;
                        }
                        tensor_destroy(tensor);
                        return 1;
                    }
                    // Attention mask
                    else if (strstr(block_comp, "attn_mask")) {
                        block->attn_mask = tensor;
                        return 1;
                    }
                }
            }
            
            // Upsample: dec.dec_list.0.layers_up.{layer_idx}.upsample.{component}
            else if (sscanf(comp, "layers_up.%d.upsample.", &idx2) == 1) {
                const char* up_comp = strstr(comp, "upsample.");
                if (up_comp) {
                    up_comp += 9;
                    
                    // idx2是layer_up的索引，对应upsample的索引
                    if (idx2 < 0 || idx2 >= 3) return 0;  // 最多3个upsample
                    
                    if (strncmp(up_comp, "expand.", 7) == 0) {
                        if (strstr(up_comp, ".weight")) {
                            if (layer->upsample[idx2]) {
                                // PyTorch的Linear权重需要转置
                                // PatchExpand的expand是Linear层: nn.Linear(dim, 2*dim)
                                // PyTorch: [out_features, in_features] = [2*dim, dim]
                                // C matmul需要: [in_features, out_features] = [dim, 2*dim]
                                if (tensor->ndim == 2) {
                                    // 创建转置后的tensor
                                    int64_t transposed_shape[] = {tensor->shape[1], tensor->shape[0]};
                                    Tensor* transposed = tensor_create(transposed_shape, 2, tensor->dtype, tensor->numa_node);
                                    
                                    if (transposed) {
                                        // 转置数据
                                        const float* src = (const float*)tensor->data;
                                        float* dst = (float*)transposed->data;
                                        int64_t rows = tensor->shape[0];
                                        int64_t cols = tensor->shape[1];
                                        
                                        for (int64_t i = 0; i < rows; i++) {
                                            for (int64_t j = 0; j < cols; j++) {
                                                dst[j * rows + i] = src[i * cols + j];
                                            }
                                        }
                                        
                                        layer->upsample[idx2]->expand_weight = transposed;
                                        tensor_destroy(tensor);  // 释放原始tensor
                                        return 1;
                                    }
                                }
                                layer->upsample[idx2]->expand_weight = tensor;
                                return 1;
                            }
                        }
                    } else if (strncmp(up_comp, "norm.", 5) == 0) {
                        if (strstr(up_comp, ".weight")) {
                            if (layer->upsample[idx2]) {
                                layer->upsample[idx2]->norm_gamma = tensor;
                                return 1;
                            }
                        } else if (strstr(up_comp, ".bias")) {
                            if (layer->upsample[idx2]) {
                                layer->upsample[idx2]->norm_beta = tensor;
                                return 1;
                            }
                        }
                    }
                }
            }
        }
        
        // Final projection: dec.final_proj_list.{idx}.weight / bias
        else if (sscanf(rest, "final_proj_list.%d.", &idx1) == 1) {
            if (idx1 < 0 || idx1 >= model->decoder.num_outputs) return 0;
            
            if (strstr(rest, ".weight")) {
                model->decoder.final_proj_weights[idx1] = tensor;
                return 1;
            } else if (strstr(rest, ".bias")) {
                model->decoder.final_proj_biases[idx1] = tensor;
                return 1;
            }
        }
    }
    
    // ==================== 其他权重 ====================
    // max_logvar, min_logvar等额外参数 (这些是训练时的参数，推理时不需要)
    if (strcmp(name, "max_logvar") == 0 || strcmp(name, "min_logvar") == 0) {
        // 这些是训练时的参数，推理时可以安全忽略
        tensor_destroy(tensor);
        return 1;
    }
    
    // 未识别的权重名称
    return 0;
}

int model_load_weights(FengWuModel* model, const char* checkpoint_path) {
    // 实现权重加载
    // 1. 打开checkpoint文件
    FILE* fp = fopen(checkpoint_path, "rb");
    if (!fp) {
        fengwu_printf("Failed to open checkpoint file: %s\n", checkpoint_path);
        return -1;
    }
    
    // 2. 读取文件头信息
    // PyTorch checkpoint通常是pickle格式，这里假设已经转换为二进制格式
    // 格式: [magic_number][version][num_tensors][tensor_metadata...][tensor_data...]
    
    uint32_t magic_number;
    uint32_t version;
    uint32_t num_tensors;
    
    if (fread(&magic_number, sizeof(uint32_t), 1, fp) != 1 ||
        fread(&version, sizeof(uint32_t), 1, fp) != 1 ||
        fread(&num_tensors, sizeof(uint32_t), 1, fp) != 1) {
        fengwu_printf("Failed to read checkpoint header\n");
        fclose(fp);
        return -1;
    }
    
    // 3. 读取每个tensor的元数据和数据
    for (uint32_t i = 0; i < num_tensors; i++) {
        // 读取tensor名称长度
        uint32_t name_len;
        if (fread(&name_len, sizeof(uint32_t), 1, fp) != 1) {
            fengwu_printf("Failed to read tensor name length\n");
            fclose(fp);
            return -1;
        }
        
        // 读取tensor名称
        char* tensor_name = (char*)fengwu_malloc(name_len + 1);
        if (fread(tensor_name, 1, name_len, fp) != name_len) {
            fengwu_printf("Failed to read tensor name\n");
            fengwu_free(tensor_name);
            fclose(fp);
            return -1;
        }
        tensor_name[name_len] = '\0';
        
        // 读取tensor shape
        uint32_t ndim;
        if (fread(&ndim, sizeof(uint32_t), 1, fp) != 1) {
            fengwu_printf("Failed to read tensor ndim\n");
            fengwu_free(tensor_name);
            fclose(fp);
            return -1;
        }
        
        int64_t* shape = (int64_t*)fengwu_malloc(ndim * sizeof(int64_t));
        if (fread(shape, sizeof(int64_t), ndim, fp) != ndim) {
            fengwu_printf("Failed to read tensor shape\n");
            fengwu_free(tensor_name);
            fengwu_free(shape);
            fclose(fp);
            return -1;
        }
        
        // 计算tensor大小
        int64_t tensor_size = 1;
        for (uint32_t j = 0; j < ndim; j++) {
            tensor_size *= shape[j];
        }
        
        // 读取tensor数据类型
        uint32_t dtype;
        if (fread(&dtype, sizeof(uint32_t), 1, fp) != 1) {
            fengwu_printf("Failed to read tensor dtype\n");
            fengwu_free(tensor_name);
            fengwu_free(shape);
            fclose(fp);
            return -1;
        }
        
        // 创建tensor并读取数据
        Tensor* tensor = tensor_create(shape, ndim, (DataType)dtype, 0);
        if (!tensor) {
            fengwu_printf("Failed to create tensor: %s\n", tensor_name);
            fengwu_free(tensor_name);
            fengwu_free(shape);
            fclose(fp);
            return -1;
        }
        
        // 按dtype使用正确元素大小读取（支持float32、int64等，便于加载relative_position_index）
        size_t elem_size = tensor_element_size((DataType)dtype);
        size_t data_size = (elem_size > 0) ? (tensor_size * elem_size) : (tensor_size * sizeof(float));
        if (fread(tensor->data, 1, data_size, fp) != data_size) {
            fengwu_printf("Failed to read tensor data: %s\n", tensor_name);
            tensor_destroy(tensor);
            fengwu_free(tensor_name);
            fengwu_free(shape);
            fclose(fp);
            return -1;
        }
        
        // 4. 根据tensor名称分配到对应的模型组件
        // 解析tensor_name并分配到正确的位置
        // 分配tensor到模型
        
        assign_weight_to_model(model, tensor_name, tensor);
        
        fengwu_free(tensor_name);
        fengwu_free(shape);
    }
    
    fclose(fp);
    
    // 预转置所有MLP的fc2权重，避免推理时重复转置
    model_pretranspose_mlp_weights(model);
    
    // 预转置所有PatchMerging的reduction权重，避免推理时重复转置
    model_pretranspose_patch_merging_weights(model);
    
    // 预计算所有RoPE sin/cos表，避免推理时重复计算
    model_precompute_rope_tables(model);
    
#if defined(USE_FP16_GEMM)
    // 将权重转换为 FP16，用于混合精度 shgemm 计算
    model_convert_weights_to_fp16(model);
#endif
    
    return 0;
}
// 预转置单个MLP的fc1权重: W[C_out, C_in] -> W_T[C_in, C_out]
static void pretranspose_mlp_fc1(MLP* mlp, int32_t numa_node) {
    if (!mlp->fc1_weight || mlp->fc1_weight_T) return;  // 无权重或已转置
    
    int64_t C_out = mlp->fc1_weight->shape[0];
    int64_t C_in  = mlp->fc1_weight->shape[1];
    
    mlp->fc1_weight_T = tensor_create((int64_t[]){C_in, C_out}, 2, DTYPE_FP32, numa_node);
    if (!mlp->fc1_weight_T) return;
    
    const float* src = (const float*)mlp->fc1_weight->data;
    float* dst = (float*)mlp->fc1_weight_T->data;
    
    for (int64_t i = 0; i < C_out; i++) {
        for (int64_t j = 0; j < C_in; j++) {
            dst[j * C_out + i] = src[i * C_in + j];
        }
    }
    
    // 释放原始权重，fc1_weight_T 已包含全部信息
    tensor_destroy(mlp->fc1_weight);
    mlp->fc1_weight = NULL;
}

// 预转置单个MLP的fc2权重: W[in_features, hidden_features] -> W_T[hidden_features, in_features]
static void pretranspose_mlp_fc2(MLP* mlp, int32_t numa_node) {
    if (!mlp->fc2_weight || mlp->fc2_weight_T) return;  // 无权重或已转置
    
    int64_t in_features = mlp->fc2_weight->shape[0];
    int64_t hidden_features = mlp->fc2_weight->shape[1];
    
    mlp->fc2_weight_T = tensor_create((int64_t[]){hidden_features, in_features}, 2, DTYPE_FP32, numa_node);
    if (!mlp->fc2_weight_T) return;
    
    const float* src = (const float*)mlp->fc2_weight->data;
    float* dst = (float*)mlp->fc2_weight_T->data;
    
    for (int64_t i = 0; i < in_features; i++) {
        for (int64_t j = 0; j < hidden_features; j++) {
            dst[j * in_features + i] = src[i * hidden_features + j];
        }
    }
    
    // 释放原始权重，fc2_weight_T 已包含全部信息
    tensor_destroy(mlp->fc2_weight);
    mlp->fc2_weight = NULL;
}

void model_pretranspose_mlp_weights(FengWuModel* model) {
    if (!model) return;
    
    int32_t numa_node = model->numa_node;
    int count = 0;
    
    // Encoder blocks
    if (model->encoder.layers) {
        for (int i = 0; i < model->encoder.num_layers; i++) {
            TransformerEncoderLayer* layer = &model->encoder.layers[i];
            if (layer->blocks) {
                for (int j = 0; j < layer->depth; j++) {
                    pretranspose_mlp_fc1(&layer->blocks[j].mlp, numa_node);
                    pretranspose_mlp_fc2(&layer->blocks[j].mlp, numa_node);
                    count++;
                }
            }
        }
    }
    
    // LG Net blocks
    if (model->lg_net.layers) {
        for (int i = 0; i < model->lg_net.num_layers; i++) {
            pretranspose_mlp_fc1(&model->lg_net.layers[i].mlp, numa_node);
            pretranspose_mlp_fc2(&model->lg_net.layers[i].mlp, numa_node);
            count++;
        }
    }
    
    // Decoder blocks
    if (model->decoder.layers) {
        int total_blocks_per_decoder = 2 * model->num_enc_stages;
        for (int i = 0; i < model->decoder.num_layers; i++) {
            TransformerDecoderLayer* layer = &model->decoder.layers[i];
            if (layer->blocks) {
                for (int j = 0; j < total_blocks_per_decoder; j++) {
                    pretranspose_mlp_fc1(&layer->blocks[j].mlp, numa_node);
                    pretranspose_mlp_fc2(&layer->blocks[j].mlp, numa_node);
                    count++;
                }
            }
        }
    }
    
    fengwu_printf("Pre-transposed fc1+fc2 weights for %d MLP blocks\n", count);
}

// 预转置单个PatchMerging的reduction权重: W[2*C, 4*C] -> W_T[4*C, 2*C]
static void pretranspose_patch_merging(PatchMerging* pm, int32_t numa_node) {
    if (!pm->reduction_weight || pm->reduction_weight_T) return;  // 无权重或已转置
    
    int64_t out_C = pm->reduction_weight->shape[0];  // 2*C
    int64_t in_C  = pm->reduction_weight->shape[1];  // 4*C
    
    pm->reduction_weight_T = tensor_create((int64_t[]){in_C, out_C}, 2, DTYPE_FP32, numa_node);
    if (!pm->reduction_weight_T) return;
    
    const float* src = (const float*)pm->reduction_weight->data;
    float* dst = (float*)pm->reduction_weight_T->data;
    
    for (int64_t i = 0; i < out_C; i++) {
        for (int64_t j = 0; j < in_C; j++) {
            dst[j * out_C + i] = src[i * in_C + j];
        }
    }
    
    // 释放原始权重，reduction_weight_T 已包含全部信息
    tensor_destroy(pm->reduction_weight);
    pm->reduction_weight = NULL;
}

void model_pretranspose_patch_merging_weights(FengWuModel* model) {
    if (!model) return;
    
    int32_t numa_node = model->numa_node;
    int count = 0;
    
    // Encoder layers 的 downsample
    if (model->encoder.layers) {
        for (int i = 0; i < model->encoder.num_layers; i++) {
            TransformerEncoderLayer* layer = &model->encoder.layers[i];
            for (int j = 0; j < 2; j++) {
                if (layer->downsample[j].reduction_weight) {
                    pretranspose_patch_merging(&layer->downsample[j], numa_node);
                    count++;
                }
            }
        }
    }
    
    fengwu_printf("Pre-transposed reduction weights for %d PatchMerging layers\n", count);
}

// 预计算单个 WindowAttnConfig 的 RoPE sin/cos 表
static void precompute_rope_for_config(WindowAttnConfig* cfg, int32_t head_dim, int32_t numa_node) {
    if (!cfg->use_rope) return;
    if (cfg->rope_sin1) return;  // 已预计算

    int32_t window_h = cfg->window_size[0];
    int32_t window_w = cfg->window_size[1];
    int32_t N = window_h * window_w;
    int32_t half_size = head_dim / 2;
    int32_t dim1_size = half_size / 2;
    int32_t dim2_size = half_size - dim1_size;

    cfg->rope_dim1_size = dim1_size;
    cfg->rope_dim2_size = dim2_size;

    cfg->rope_sin1 = (float*)fengwu_malloc((size_t)N * dim1_size * sizeof(float));
    cfg->rope_cos1 = (float*)fengwu_malloc((size_t)N * dim1_size * sizeof(float));
    cfg->rope_sin2 = (float*)fengwu_malloc((size_t)N * dim2_size * sizeof(float));
    cfg->rope_cos2 = (float*)fengwu_malloc((size_t)N * dim2_size * sizeof(float));

    if (!cfg->rope_sin1 || !cfg->rope_cos1 || !cfg->rope_sin2 || !cfg->rope_cos2) {
        fengwu_eprintf("ERROR: Failed to allocate RoPE precomputed tables\n");
        return;
    }

    for (int32_t h = 0; h < window_h; h++) {
        for (int32_t w = 0; w < window_w; w++) {
            int32_t pos = h * window_w + w;

            for (int32_t d = 0; d < dim1_size; d++) {
                double freq_seq = (double)d / (double)dim1_size;
                double inv_freq = pow(10000.0, -freq_seq);
                double angle = (double)h * inv_freq;
                cfg->rope_sin1[pos * dim1_size + d] = (float)sin(angle);
                cfg->rope_cos1[pos * dim1_size + d] = (float)cos(angle);
            }

            for (int32_t d = 0; d < dim2_size; d++) {
                double freq_seq = (double)d / (double)dim2_size;
                double inv_freq = pow(10000.0, -freq_seq);
                double angle = (double)w * inv_freq;
                cfg->rope_sin2[pos * dim2_size + d] = (float)sin(angle);
                cfg->rope_cos2[pos * dim2_size + d] = (float)cos(angle);
            }
        }
    }
}

void model_precompute_rope_tables(FengWuModel* model) {
    if (!model || !model->use_rope) return;

    int32_t numa_node = model->numa_node;
    int count = 0;

    // Encoder blocks
    if (model->encoder.layers) {
        for (int i = 0; i < model->encoder.num_layers; i++) {
            TransformerEncoderLayer* layer = &model->encoder.layers[i];
            if (layer->blocks) {
                for (int j = 0; j < layer->depth; j++) {
                    int32_t head_dim = layer->blocks[j].dim / layer->blocks[j].attn_config.num_heads;
                    precompute_rope_for_config(&layer->blocks[j].attn_config, head_dim, numa_node);
                    count++;
                }
            }
        }
    }

    // LG Net blocks
    if (model->lg_net.layers) {
        for (int i = 0; i < model->lg_net.num_layers; i++) {
            int32_t head_dim = model->lg_net.layers[i].dim / model->lg_net.layers[i].attn_config.num_heads;
            precompute_rope_for_config(&model->lg_net.layers[i].attn_config, head_dim, numa_node);
            count++;
        }
    }

    // Decoder blocks
    if (model->decoder.layers) {
        int total_blocks_per_decoder = 2 * model->num_enc_stages;
        for (int i = 0; i < model->decoder.num_layers; i++) {
            TransformerDecoderLayer* layer = &model->decoder.layers[i];
            if (layer->blocks) {
                for (int j = 0; j < total_blocks_per_decoder; j++) {
                    int32_t head_dim = layer->blocks[j].dim / layer->blocks[j].attn_config.num_heads;
                    precompute_rope_for_config(&layer->blocks[j].attn_config, head_dim, numa_node);
                    count++;
                }
            }
        }
    }

    fengwu_printf("Pre-computed RoPE sin/cos tables for %d attention blocks\n", count);
}

void model_forward(FengWuModel* model, const Tensor* input, Tensor* output) {
    TIMING_FUNC_START();
    fengwu_printf("=== Model Forward Pass ===\n");
    {
        char _mb1[64], _mb2[64];
        size_t _cur = memtrack_get_current();
        size_t _peak = memtrack_get_peak();
        if (_cur >= 1024*1024) snprintf(_mb1, 64, "%.2f MB", (double)_cur/(1024.0*1024.0));
        else snprintf(_mb1, 64, "%zu B", _cur);
        if (_peak >= 1024*1024) snprintf(_mb2, 64, "%.2f MB", (double)_peak/(1024.0*1024.0));
        else snprintf(_mb2, 64, "%zu B", _peak);
        fengwu_printf("[MEMTRACK] model_forward BEGIN: current=%s, peak=%s\n", _mb1, _mb2);
    }
    fflush(stdout);
    #if defined(ARCH_X86) || defined(ARCH_920F)
    int max_th = omp_get_max_threads();
    if (max_th <= 0) max_th = 8;
    // 创建操作上下文 - 每次调用都使用全新的上下文
    OpContext ctx = {
        .num_threads = max_th,
        .numa_node = model->numa_node,
        .use_hbm = fengwu_hbm_available(),
        .workspace = NULL,
        .workspace_size = 0
    };
    #else
    // 创建操作上下文 - 每次调用都使用全新的上下文
    OpContext ctx = {
        .num_threads = 8,
        .numa_node = model->numa_node,
        .use_hbm = 0,
        .workspace = NULL,
        .workspace_size = 0
    };
    #endif
    // 完整实现的前向传播流程
    
    // 1. Encoder前向
    TIMING_START("model_forward::encoder_preparation");
    // 输出: [B, H/(2^num_enc_stages), W/(2^num_enc_stages), embed_dim]
    // 下采样次数 = num_enc_stages (patch_embed + (num_enc_stages-1) PatchMerging)
    int downsample_factor = 1 << model->num_enc_stages;  // 2^num_enc_stages
    int64_t enc_H = model->img_size[0] / downsample_factor;
    int64_t enc_W = model->img_size[1] / downsample_factor;
    
    int64_t encoder_out_shape[] = {1, enc_H, enc_W, 1152};  // encoder输出1152通道，必须与encoder_forward写入一致
    Tensor* encoder_out = tensor_create_hbm(encoder_out_shape, 4, DTYPE_FP32, model->numa_node);
    if (!encoder_out) {
        fengwu_printf("Failed to create encoder output tensor\n");
        return;
    }
    
    // 分配skip connections数组
    // 每个 encoder 有 num_enc_stages 个 skip connections
    Tensor*** skip_connections = (Tensor***)fengwu_malloc(6 * sizeof(Tensor**));
    if (!skip_connections) {
        fengwu_printf("Failed to allocate skip connections\n");
        tensor_destroy(encoder_out);
        return;
    }
    
    for (int i = 0; i < 6; i++) {
        skip_connections[i] = (Tensor**)fengwu_malloc(model->num_enc_stages * sizeof(Tensor*));
        if (skip_connections[i]) {
            for (int j = 0; j < model->num_enc_stages; j++) {
                skip_connections[i][j] = NULL;
            }
        }
    }
    TIMING_END("model_forward::encoder_preparation");
    
    fengwu_printf("Running encoder...\n");
    fflush(stdout);
    memtrack_stage_begin("encoder_forward");
    TIMING_START("model_forward::encoder_forward");
    encoder_forward(&model->encoder, input, encoder_out, skip_connections, &ctx);
    TIMING_END("model_forward::encoder_forward");
    memtrack_stage_end("encoder_forward");
    fflush(stdout);
    
    // 2. LG Net前向
    TIMING_START("model_forward::lg_net_preparation");
    TIMING_END("model_forward::lg_net_preparation");
    
    fengwu_printf("Running LG Net...\n");
    fflush(stdout);
    memtrack_stage_begin("lg_net_forward");
    TIMING_START("model_forward::lg_net_forward");
    Tensor* lg_out = lg_net_forward(&model->lg_net, encoder_out, &ctx, encoder_out);
    TIMING_END("model_forward::lg_net_forward");
    memtrack_stage_end("lg_net_forward");
    // encoder_out 已在 lg_net_forward 内部 position encoding 完成后释放
    encoder_out = NULL;
    fengwu_printf("LG Net output shape: [%ld, %ld, %ld, %ld]\n",
           lg_out->shape[0], lg_out->shape[1], 
           lg_out->shape[2], lg_out->shape[3]);
    
#if FENGWU_VERBOSE
    // 打印lg_net输出统计（两遍遍历 ~18.7M floats，仅调试时启用）
    {
        const float* lg_data = (const float*)lg_out->data;
        int64_t lg_size = lg_out->size;
        float lg_mean = 0.0f, lg_min = lg_data[0], lg_max = lg_data[0];
        int64_t min_pos = 0, max_pos = 0;
        
        for (int64_t i = 0; i < lg_size; i++) {
            lg_mean += lg_data[i];
            if (lg_data[i] < lg_min) {
                lg_min = lg_data[i];
                min_pos = i;
            }
            if (lg_data[i] > lg_max) {
                lg_max = lg_data[i];
                max_pos = i;
            }
        }
        lg_mean /= lg_size;
        float lg_std = 0.0f;
        for (int64_t i = 0; i < lg_size; i++) {
            float diff = lg_data[i] - lg_mean;
            lg_std += diff * diff;
        }
        lg_std = sqrtf(lg_std / lg_size);
        
        int64_t H = lg_out->shape[1];
        int64_t W = lg_out->shape[2];
        int64_t C = lg_out->shape[3];
        
        int64_t min_b = min_pos / (H * W * C);
        int64_t min_h = (min_pos / (W * C)) % H;
        int64_t min_w = (min_pos / C) % W;
        int64_t min_c = min_pos % C;
        
        int64_t max_b = max_pos / (H * W * C);
        int64_t max_h = (max_pos / (W * C)) % H;
        int64_t max_w = (max_pos / C) % W;
        int64_t max_c = max_pos % C;
        
        fengwu_printf("LG_NET OUTPUT: mean=%.6f, std=%.6f, min=%.6f, max=%.6f\n",
               lg_mean, lg_std, lg_min, lg_max);
        fengwu_printf("Min position: (%ld, %ld, %ld, %ld), value: %.6f\n",
               min_b, min_h, min_w, min_c, lg_min);
        fengwu_printf("Max position: (%ld, %ld, %ld, %ld), value: %.6f\n",
               max_b, max_h, max_w, max_c, lg_max);
    }
#endif
    fflush(stdout);
    
    // 3. Decoder前向
    fengwu_printf("Running decoder...\n");
    fflush(stdout);
    memtrack_stage_begin("decoder_forward");
    TIMING_START("model_forward::decoder_forward");
    decoder_forward(&model->decoder, lg_out, skip_connections, output, model->num_enc_stages,
                   model->decoder_kernel_size[0], model->decoder_kernel_size[1],
                   model->decoder_stride[0], model->decoder_stride[1], &ctx);
    TIMING_END("model_forward::decoder_forward");
    memtrack_stage_end("decoder_forward");
    
    // 清理时间统计
    TIMING_START("model_forward::cleanup");
    fengwu_printf("Decoder output shape: [%ld, %ld, %ld, %ld]\n",
           output->shape[0], output->shape[1], 
           output->shape[2], output->shape[3]);
    fflush(stdout);
    
    // 清理中间结果
    // encoder_out 已在 lg_net_forward 内部提前释放
    if (encoder_out) tensor_destroy(encoder_out);
    tensor_destroy(lg_out);
    
    // 释放skip_connections
    int32_t num_encoders = 6;
    for (int i = 0; i < num_encoders; i++) {
        if (skip_connections[i]) {
            for (int j = 0; j < model->num_enc_stages; j++) {
                if (skip_connections[i][j]) tensor_destroy(skip_connections[i][j]);
            }
            fengwu_free(skip_connections[i]);
        }
    }
    fengwu_free(skip_connections);
    TIMING_END("model_forward::cleanup");
    
    fengwu_printf("=== Forward Pass Complete ===\n\n");
    {
        char _mb1[64], _mb2[64];
        size_t _cur = memtrack_get_current();
        size_t _peak = memtrack_get_peak();
        if (_cur >= 1024*1024) snprintf(_mb1, 64, "%.2f MB", (double)_cur/(1024.0*1024.0));
        else snprintf(_mb1, 64, "%zu B", _cur);
        if (_peak >= 1024*1024) snprintf(_mb2, 64, "%.2f MB", (double)_peak/(1024.0*1024.0));
        else snprintf(_mb2, 64, "%zu B", _peak);
        fengwu_printf("[MEMTRACK] model_forward END: current=%s, peak=%s\n", _mb1, _mb2);
    }
    fflush(stdout);
    TIMING_FUNC_END();
}

// ==================== 主要组件前向函数 ====================

void encoder_forward(const EncoderNet* encoder, const Tensor* input, 
                    Tensor* output, Tensor*** skip_connections, OpContext* ctx) {
    TIMING_FUNC_START();
    // input: [B, C_in, H, W] - 需要先split成6个部分
    // inchans_list = [4, 13, 13, 13, 13, 13] - 根据Python模型配置
    
    int32_t inchans_list[] = {4, 13, 13, 13, 13, 13};
    int32_t num_encoders = 6;
    
    int64_t B = input->shape[0];
    int64_t C_total = input->shape[1];
    int64_t H = input->shape[2];
    int64_t W = input->shape[3];
    
    // Split input按通道维度分割 - NCHW format
    TIMING_START("encoder_forward::input_split");
    Tensor** input_splits = (Tensor**)fengwu_malloc_hbm(num_encoders * sizeof(Tensor*));
    int64_t channel_offset = 0;
    
    for (int i = 0; i < num_encoders; i++) {
        int64_t split_shape[] = {B, inchans_list[i], H, W};
        input_splits[i] = tensor_create_hbm(split_shape, 4, DTYPE_FP32, ctx->numa_node);
        
        // 复制对应通道的数据
        const float* src = (const float*)input->data;
        float* dst = (float*)input_splits[i]->data;
        
        int64_t spatial_size = H * W;
        
        #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B; b++) {
            for (int64_t c = 0; c < inchans_list[i]; c++) {
                int64_t src_channel = channel_offset + c;
                const float* src_ptr = &src[(b * C_total + src_channel) * spatial_size];
                float* dst_ptr = &dst[(b * inchans_list[i] + c) * spatial_size];
                memcpy(dst_ptr, src_ptr, spatial_size * sizeof(float));
            }
        }
        
        channel_offset += inchans_list[i];
    }
    TIMING_END("encoder_forward::input_split");
    
    // 从第一个encoder layer获取配置信息
    int32_t num_enc_stages = encoder->num_enc_stages;  // 从模型配置读取
    int32_t* enc_depths = encoder->enc_depths;          // 从模型配置读取
    int32_t base_dim = encoder->embed_dim;              // 基础维度，通常是96
    
    // 每个encoder独立处理
    Tensor** encoder_outputs = (Tensor**)fengwu_malloc_hbm(num_encoders * sizeof(Tensor*));
    
    for (int i = 0; i < num_encoders; i++) {
        char _enc_timing_name[64];
        snprintf(_enc_timing_name, sizeof(_enc_timing_name), "encoder_forward::encoder_%d_total", i);
        double _enc_t0 = timing_start(_enc_timing_name);
        
        Tensor** skip_pair = skip_connections[i];
        
        // ========== 1. Patch Embedding ==========
        // [B, C, H, W] -> [B, L, C] -> [B, H/stride, W/stride, C]
        int64_t H_patch = H / encoder->layers[i].patch_embed.stride[0];
        int64_t W_patch = W / encoder->layers[i].patch_embed.stride[1];
        int64_t L = H_patch * W_patch;
        
        int64_t patch_emb_shape[] = {B, L, base_dim};
        Tensor* patch_emb_out = tensor_create_hbm(patch_emb_shape, 3, DTYPE_FP32, ctx->numa_node);
        TIMING_START("encoder_forward::patch_embed_forward");
        patch_embed_forward(&encoder->layers[i].patch_embed, input_splits[i], patch_emb_out, ctx);
        TIMING_END("encoder_forward::patch_embed_forward");
        
        // ========== 2. 添加绝对位置编码 (如果有) ==========
        if (encoder->layers[i].absolute_pos_embed) {
            TIMING_START("encoder_forward::absolute_pos_embed");
            const float* pos_embed = (const float*)encoder->layers[i].absolute_pos_embed->data;
            float* patch_data = (float*)patch_emb_out->data;
            
            #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
            for (int64_t b = 0; b < B; b++) {
                for (int64_t l = 0; l < L; l++) {
                    for (int64_t c = 0; c < base_dim; c++) {
                        double in_val = (double)patch_data[(b * L + l) * base_dim + c];
                        double pos_val = (double)pos_embed[l * base_dim + c];
                        patch_data[(b * L + l) * base_dim + c] = (float)(in_val + pos_val);
                    }
                }
            }
            TIMING_END("encoder_forward::absolute_pos_embed");
        }
        
        // ========== 3. View: [B, L, C] -> [B, H, W, C] ==========
        TIMING_START("encoder_forward::view_reshape");
        int64_t patch_nhwc_shape[] = {B, H_patch, W_patch, base_dim};
        Tensor* patch_out = tensor_create_hbm(patch_nhwc_shape, 4, DTYPE_FP32, ctx->numa_node);
        
        const float* emb_data = (const float*)patch_emb_out->data;
        float* nhwc_data = (float*)patch_out->data;
        
        #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B; b++) {
            for (int64_t l = 0; l < L; l++) {
                int64_t h = l / W_patch;
                int64_t w = l % W_patch;
                for (int64_t c = 0; c < base_dim; c++) {
                    int64_t src_idx = (b * L + l) * base_dim + c;
                    int64_t dst_idx = ((b * H_patch + h) * W_patch + w) * base_dim + c;
                    nhwc_data[dst_idx] = emb_data[src_idx];
                }
            }
        }
        tensor_destroy(patch_emb_out);
        TIMING_END("encoder_forward::view_reshape");
        
        // ========== 4. 动态处理所有 stage ==========
        Tensor* stage_out = patch_out;
        int32_t block_offset = 0;  // 当前已处理的block数量
        
        for (int32_t stage = 0; stage < num_enc_stages; stage++) {
            int32_t stage_depth = enc_depths[stage];
            int32_t stage_dim = base_dim * (1 << stage);  // 96, 192, 384, ...
            
            // 如果不是第一个stage，先进行 PatchMerging 下采样
            if (stage > 0) {
                int64_t curr_H = stage_out->shape[1];
                int64_t curr_W = stage_out->shape[2];
                int64_t merge_shape[] = {B, curr_H / 2, curr_W / 2, stage_dim};
                Tensor* merged = tensor_create_hbm(merge_shape, 4, DTYPE_FP32, ctx->numa_node);
                
                char _pm_name[64];
                snprintf(_pm_name, sizeof(_pm_name), "encoder_forward::patch_merging_enc%d_stage%d", i, stage);
                double _pm_t0 = timing_start(_pm_name);
                patch_merging_forward(&encoder->layers[i].downsample[stage - 1], stage_out, merged, ctx);
                timing_end(_pm_name, _pm_t0);
                
                tensor_destroy(stage_out);
                stage_out = merged;
            }
            
            // 处理当前stage的所有blocks（双缓冲复用）
            char _sb_name[64];
            snprintf(_sb_name, sizeof(_sb_name), "encoder_forward::swin_blocks_enc%d_stage%d", i, stage);
            double _sb_t0 = timing_start(_sb_name);
            if (stage_depth > 0) {
                Tensor* buf_a = tensor_create_hbm(stage_out->shape, stage_out->ndim, DTYPE_FP32, ctx->numa_node);
                Tensor* buf_b = (stage_depth > 1) ? tensor_create_hbm(stage_out->shape, stage_out->ndim, DTYPE_FP32, ctx->numa_node) : NULL;
                
                // block 0: stage_out -> buf_a
                swin_block_forward(&encoder->layers[i].blocks[block_offset], stage_out, buf_a, ctx);
                // 释放初始输入（patch_out 或 merged）
                if (stage == 0) {
                    tensor_destroy(patch_out);
                    patch_out = NULL;
                } else {
                    tensor_destroy(stage_out);
                }
                
                // 后续 blocks 在 buf_a / buf_b 之间交替
                for (int32_t j = 1; j < stage_depth; j++) {
                    Tensor* src = (j % 2 == 1) ? buf_a : buf_b;
                    Tensor* dst = (j % 2 == 1) ? buf_b : buf_a;
                    swin_block_forward(&encoder->layers[i].blocks[block_offset + j], src, dst, ctx);
                }
                
                // 确定最终结果所在的 buffer
                if (stage_depth % 2 == 1) {
                    // 奇数个 block，结果在 buf_a
                    stage_out = buf_a;
                    if (buf_b) tensor_destroy(buf_b);
                } else {
                    // 偶数个 block，结果在 buf_b
                    stage_out = buf_b;
                    tensor_destroy(buf_a);
                }
            }
            timing_end(_sb_name, _sb_t0);
            
            // 保存当前stage的输出作为skip connection
            TIMING_START("encoder_forward::skip_connection_save");
#if defined(USE_FP16_GEMM)
            //skip_pair[stage] = tensor_create_fp16_from_fp32(stage_out, stage_out->use_hbm);
            skip_pair[stage] = tensor_create_fp16_from_fp32(stage_out, 0);
#else
            skip_pair[stage] = tensor_create(stage_out->shape, stage_out->ndim, DTYPE_FP32, ctx->numa_node);
            memcpy(skip_pair[stage]->data, stage_out->data, stage_out->size * sizeof(float));
#endif
            TIMING_END("encoder_forward::skip_connection_save");
            block_offset += stage_depth;
        }
        
        // ========== 5. Apply Final Norm Layer ==========
        TIMING_START("encoder_forward::final_norm");
        Tensor* normed_out = tensor_create_hbm(stage_out->shape, stage_out->ndim, DTYPE_FP32, ctx->numa_node);
        
        if (encoder->layers[i].norm_gamma && encoder->layers[i].norm_beta) {
#ifdef ELO
            op_layer_norm(stage_out, encoder->layers[i].norm_gamma,
                          encoder->layers[i].norm_beta, normed_out, 1e-6f, ctx);
#else
            const float* gamma = (const float*)encoder->layers[i].norm_gamma->data;
            const float* beta = (const float*)encoder->layers[i].norm_beta->data;
            const float* input_data = (const float*)stage_out->data;
            float* output_data = (float*)normed_out->data;
            
            int64_t B_norm = stage_out->shape[0];
            int64_t H_norm = stage_out->shape[1];
            int64_t W_norm = stage_out->shape[2];
            int64_t C_norm = stage_out->shape[3];
            int64_t HW_norm = H_norm * W_norm;
            float eps = 1e-6f;
            
            #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
            for (int64_t b = 0; b < B_norm; b++) {
                for (int64_t hw = 0; hw < HW_norm; hw++) {
                    int64_t offset = (b * HW_norm + hw) * C_norm;
                    const float* x = &input_data[offset];
                    float* y = &output_data[offset];
                    
                    double mean = 0.0;
                    for (int64_t c = 0; c < C_norm; c++) {
                        mean += (double)x[c];
                    }
                    mean /= (double)C_norm;
                    float mean_f = (float)mean;
                    
                    double var = 0.0;
                    for (int64_t c = 0; c < C_norm; c++) {
                        double diff = (double)x[c] - mean;
                        var += diff * diff;
                    }
                    var /= (double)C_norm;
                    
                    float inv_std = 1.0f / sqrtf((float)(var + (double)eps));
                    for (int64_t c = 0; c < C_norm; c++) {
                        y[c] = ((float)x[c] - mean_f) * inv_std * gamma[c] + beta[c];
                    }
                }
            }
#endif
        } else {
            memcpy(normed_out->data, stage_out->data, stage_out->size * sizeof(float));
        }
        
        tensor_destroy(stage_out);
        encoder_outputs[i] = normed_out;
        TIMING_END("encoder_forward::final_norm");
        
        // 提前释放 input_splits[i]，encoder i 已处理完毕不再需要
        tensor_destroy(input_splits[i]);
        input_splits[i] = NULL;
        
        timing_end(_enc_timing_name, _enc_t0);
    }
    
    // ========== 6. Concat 所有 encoder 输出 ==========
    // 动态计算每个encoder的输出维度
    // 每个encoder的输出维度 = base_dim * 2^(num_enc_stages - 1)
    // 例如：base_dim=96, num_enc_stages=2 -> 96*2=192
    //       base_dim=96, num_enc_stages=3 -> 96*4=384
    int64_t encoder_out_dim = base_dim * (1 << (num_enc_stages - 1));
    int64_t concat_C = num_encoders * encoder_out_dim;
    int64_t H_out = encoder_outputs[0]->shape[1];
    int64_t W_out = encoder_outputs[0]->shape[2];
    int64_t concat_shape[] = {B, H_out, W_out, concat_C};
    Tensor* concat_out = tensor_create_hbm(concat_shape, 4, DTYPE_FP32, ctx->numa_node);
    float* concat_data = (float*)concat_out->data;
    
    int64_t HW = H_out * W_out;
    
    TIMING_START("encoder_forward::concat");
    // 使用静态调度确保确定性执行顺序
    #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
    for (int64_t b = 0; b < B; b++) {
        for (int64_t hw = 0; hw < HW; hw++) {
            for (int i = 0; i < num_encoders; i++) {
                const float* src = (const float*)encoder_outputs[i]->data;
                float* dst = &concat_data[(b * HW + hw) * concat_C + i * encoder_out_dim];
                const float* src_ptr = &src[(b * HW + hw) * encoder_out_dim];
                memcpy(dst, src_ptr, encoder_out_dim * sizeof(float));
            }
        }
    }
    TIMING_END("encoder_forward::concat");
    
    // 提前释放 encoder_outputs，concat 已完成数据拷贝
    for (int i = 0; i < num_encoders; i++) {
        tensor_destroy(encoder_outputs[i]);
        encoder_outputs[i] = NULL;
    }
    
    // ========== 7. Apply Projection layer ==========
    // Python: out_data = self.proj(torch.cat(last_data_list, dim=-1))
    // proj: Linear(concat_C, embed_dim)
    // 对于 128x256: Linear(6*192=1152, 1152)
    // 对于 1440x721: Linear(6*384=2304, 1152)
    
    int64_t proj_in_features = concat_C;
    int64_t proj_out_features = encoder->lg_net_embed_dim;  // 通常是1152
    
    // 检查投影权重的形状是否正确
    int proj_weights_valid = 0;
    if (encoder->proj_weight && encoder->proj_bias) {
        if (encoder->proj_weight->shape[0] == proj_out_features && 
            encoder->proj_weight->shape[1] == proj_in_features &&
            encoder->proj_bias->shape[0] == proj_out_features) {
            proj_weights_valid = 1;
        } else {
            fengwu_printf("WARNING: Projection weights shape mismatch!\n");
            fengwu_printf("  Expected: weight=[%ld, %ld], bias=[%ld]\n", 
                   proj_out_features, proj_in_features, proj_out_features);
            fengwu_printf("  Got: weight=[%ld, %ld], bias=[%ld]\n",
                   encoder->proj_weight->shape[0], encoder->proj_weight->shape[1],
                   encoder->proj_bias->shape[0]);
        }
    }
    
    if (proj_weights_valid) {
        // 应用Linear层：y = x @ W^T + b
        // W shape: [proj_out_features, proj_in_features]
        // x shape: [B, H, W, proj_in_features]
        // y shape: [B, H, W, proj_out_features]
        TIMING_START("encoder_forward::projection");
        const float* x = (const float*)concat_out->data;
        const float* w = (const float*)encoder->proj_weight->data;
        const float* b = (const float*)encoder->proj_bias->data;
        float* y = (float*)output->data;
        
        int64_t HW = H_out * W_out;
        
#if defined(EPO) && (defined(ARCH_920F) || defined(ARCH_X86))
        // sgemm_ 优化路径：行主序 C[M,N] = A[M,K] * B[N,K]^T
        // 等价于列主序 sgemm_('T', 'N', N, M, K, alpha, B, K, A, K, beta, C, N)
        // 其中 M = B*HW, N = proj_out_features, K = proj_in_features
        {
            int M_i = (int)(B * HW);
            int N_i = (int)proj_out_features;
            int K_i = (int)proj_in_features;
            float alpha_val = 1.0f;
            float beta_val = 0.0f;
            
            int64_t proj_mnk = (int64_t)M_i * N_i * K_i;
            if (proj_mnk > 1000000LL) {
                // 大矩阵：动态获取线程数并行
                int max_th = omp_get_max_threads();
                if (max_th <= 0) max_th = 8;
                int num_par_threads = max_th;
                #pragma omp parallel num_threads(num_par_threads)
                {
                    int tid = omp_get_thread_num();
                    int nthreads = omp_get_num_threads();
                    int rows_per_thread = M_i / nthreads;
                    int remainder = M_i % nthreads;
                    int my_start = tid * rows_per_thread + (tid < remainder ? tid : remainder);
                    int my_rows = rows_per_thread + (tid < remainder ? 1 : 0);
                    
                    if (my_rows > 0) {
                        const float* a_chunk = x + (int64_t)my_start * K_i;
                        float* c_chunk = y + (int64_t)my_start * N_i;
                        char transa = 'T';
                        char transb = 'N';
                        sgemm_(&transa, &transb, &N_i, &my_rows, &K_i,
                               &alpha_val, w, &K_i,
                               a_chunk, &K_i,
                               &beta_val, c_chunk, &N_i);
                    }
                }
            } else {
                // 小矩阵：单线程调用 sgemm_，避免多线程开销
                char transa = 'T';
                char transb = 'N';
                sgemm_(&transa, &transb, &N_i, &M_i, &K_i,
                       &alpha_val, w, &K_i,
                       x, &K_i,
                       &beta_val, y, &N_i);
            }
            
            // 手动加上 bias: y[m][n] += b[n]
            int64_t total_rows = B * HW;
            #pragma omp parallel for num_threads(ctx->num_threads)
            for (int64_t row = 0; row < total_rows; row++) {
                float* y_ptr = &y[row * proj_out_features];
                for (int64_t c = 0; c < proj_out_features; c++) {
                    y_ptr[c] += b[c];
                }
            }
        }
#else
        #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
        for (int64_t b_idx = 0; b_idx < B; b_idx++) {
            for (int64_t hw = 0; hw < HW; hw++) {
                const float* x_ptr = &x[(b_idx * HW + hw) * proj_in_features];
                float* y_ptr = &y[(b_idx * HW + hw) * proj_out_features];
                
                // 计算 y = x @ W^T + b
                for (int64_t out_c = 0; out_c < proj_out_features; out_c++) {
                    double sum = (double)b[out_c];
                    
                    for (int64_t in_c = 0; in_c < proj_in_features; in_c++) {
                        sum += (double)x_ptr[in_c] * (double)w[out_c * proj_in_features + in_c];
                    }
                    
                    y_ptr[out_c] = (float)sum;
                }
            }
        }
#endif
        TIMING_END("encoder_forward::projection");
        
        output->shape[3] = proj_out_features;
    } else {
        // 如果投影权重无效，直接复制 concat 输出（可能维度不匹配）
        if (concat_C == proj_out_features) {
            memcpy(output->data, concat_out->data, concat_out->size * sizeof(float));
            output->shape[3] = proj_out_features;
        } else {
            fengwu_eprintf( "ERROR: Cannot apply projection and dimensions don't match!\n");
            fengwu_eprintf( "  concat_C=%ld, expected output=%ld\n", concat_C, proj_out_features);
            // 填充零以避免未初始化内存
            memset(output->data, 0, B * H_out * W_out * proj_out_features * sizeof(float));
            output->shape[3] = proj_out_features;
        }
    }
    
    // 提前释放 concat_out，projection 已完成
    tensor_destroy(concat_out);
    concat_out = NULL;
    
#if FENGWU_VERBOSE
    // Print encoder output stats to compare with Python（两遍遍历，仅调试时启用）
    TIMING_START("encoder_forward::output_stats");
    {
        const float* output_data = (const float*)output->data;
        int64_t out_B = output->shape[0];
        int64_t out_H = output->shape[1];
        int64_t out_W = output->shape[2];
        int64_t out_C = output->shape[3];
        int64_t output_size = out_B * out_H * out_W * out_C;
        
        float enc_mean = 0.0f, enc_min = output_data[0], enc_max = output_data[0];
        int64_t min_idx = 0, max_idx = 0;
        
        for (int64_t k = 0; k < output_size; k++) {
            enc_mean += output_data[k];
            if (output_data[k] < enc_min) {
                enc_min = output_data[k];
                min_idx = k;
            }
            if (output_data[k] > enc_max) {
                enc_max = output_data[k];
                max_idx = k;
            }
        }
        enc_mean /= output_size;
        float enc_std = 0.0f;
        for (int64_t k = 0; k < output_size; k++) {
            float diff = output_data[k] - enc_mean;
            enc_std += diff * diff;
        }
        enc_std = sqrtf(enc_std / output_size);
        
        int64_t min_b = min_idx / (out_H * out_W * out_C);
        int64_t min_h = (min_idx % (out_H * out_W * out_C)) / (out_W * out_C);
        int64_t min_w = (min_idx % (out_W * out_C)) / out_C;
        int64_t min_c = min_idx % out_C;
        
        int64_t max_b = max_idx / (out_H * out_W * out_C);
        int64_t max_h = (max_idx % (out_H * out_W * out_C)) / (out_W * out_C);
        int64_t max_w = (max_idx % (out_W * out_C)) / out_C;
        int64_t max_c = max_idx % out_C;
        
        fengwu_printf("Encoder output shape: [%ld, %ld, %ld, %ld]\n", out_B, out_H, out_W, out_C);
        fengwu_printf("ENCODER OUTPUT: mean=%.6f, std=%.6f, min=%.6f, max=%.6f\n",
               enc_mean, enc_std, enc_min, enc_max);
        fengwu_printf("ENCODER OUTPUT MIN position (b,h,w,c): (%ld, %ld, %ld, %ld), value=%.6f\n",
               min_b, min_h, min_w, min_c, enc_min);
        fengwu_printf("ENCODER OUTPUT MAX position (b,h,w,c): (%ld, %ld, %ld, %ld), value=%.6f\n",
               max_b, max_h, max_w, max_c, enc_max);
    }
    TIMING_END("encoder_forward::output_stats");
#endif
    
    // 清理资源
    TIMING_START("encoder_forward::cleanup");
    if (concat_out) tensor_destroy(concat_out);
    for (int i = 0; i < num_encoders; i++) {
        if (encoder_outputs[i]) tensor_destroy(encoder_outputs[i]);
        if (input_splits[i]) tensor_destroy(input_splits[i]);
    }
    fengwu_free(encoder_outputs);
    fengwu_free(input_splits);
    TIMING_END("encoder_forward::cleanup");
    
    fengwu_printf("DEBUG: encoder_forward completed\n");
    TIMING_FUNC_END();
}

Tensor* lg_net_forward(const LGNet* net, const Tensor* input, OpContext* ctx,
                       Tensor* input_to_release) {
    TIMING_FUNC_START();
    // input: [B, H, W, C]
    
    int64_t B = input->shape[0];
    int64_t H = input->shape[1];
    int64_t W = input->shape[2];
    int64_t C = input->shape[3];
    int64_t L = H * W;
    
    // 预分配双缓冲（在position encoding之前，这样可以复用buf_a存放pos_added结果）
    Tensor* buf_a = tensor_create(input->shape, input->ndim, DTYPE_FP32, ctx->numa_node);
    Tensor* buf_b = tensor_create(input->shape, input->ndim, DTYPE_FP32, ctx->numa_node);
    
    // 1. 添加位置编码 — 直接写入buf_a，省去独立的pos_added分配
    TIMING_START("lg_net_forward::position_encoding");
    const float* in_data = (const float*)input->data;
    const float* pos_embed = (const float*)net->pos_embed->data;
    float* pos_data = (float*)buf_a->data;
    
    // float + float 无需 double 提升：输入输出均为 FP32，加法精度足够
    // 使用 float 可充分利用 SVE 512-bit 向量宽度（16 float vs 8 double）
    int64_t total = B * H * W * C;
    #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
    for (int64_t i = 0; i < total; i++) {
        pos_data[i] = in_data[i] + pos_embed[i % (H * W * C)];
    }
    TIMING_END("lg_net_forward::position_encoding");
    
    // Position encoding完成后，input不再被读取，提前释放调用方传入的tensor以降低peak memory
    if (input_to_release) {
        tensor_destroy(input_to_release);
    }
    
    // 2. 多层Transformer（双缓冲复用）
    // lg_depths = [4, 4, 4], 共12层
    // 优化：position encoding结果已在buf_a中，直接从buf_a开始双缓冲
    Tensor* current = buf_a;
    int buf_flag = 1;  // buf_a已被占用，下一次写入buf_b
    
    int layer_idx = 0;
    for (int i = 0; i < net->num_stages; i++) {
        int depth = net->depths[i];
        for (int j = 0; j < depth; j++) {
            Tensor* dst = (buf_flag == 0) ? buf_a : buf_b;
            // 添加每层的详细统计
            char timing_name[256];
            snprintf(timing_name, sizeof(timing_name), "lg_net_forward::swin_block_forward_layer_%d_stage_%d", layer_idx, i);
            double layer_start = timing_start(timing_name);
            // 同时开始聚合统计
            double aggregate_start = timing_start("lg_net_forward::swin_block_forward");
            swin_block_forward(&net->layers[layer_idx], current, dst, ctx);
            // 结束两个统计
            timing_end(timing_name, layer_start);
            timing_end("lg_net_forward::swin_block_forward", aggregate_start);
            
            current = dst;
            buf_flag = 1 - buf_flag;
            layer_idx++;
        }
    }
    
    // 3. 返回当前缓冲区，销毁另一个
    Tensor* other = (current == buf_a) ? buf_b : buf_a;
    tensor_destroy(other);
    TIMING_FUNC_END();
    return current;
}

void decoder_forward(const DecoderNet* decoder, const Tensor* input, 
                    Tensor*** skip_connections, Tensor* output, int32_t num_enc_stages, 
                    int32_t decoder_kernel_h, int32_t decoder_kernel_w,
                    int32_t decoder_stride_h, int32_t decoder_stride_w, OpContext* ctx) {
    TIMING_FUNC_START();
    // input: [B, H, W, 1152]
    // num_enc_stages: 2 (128x256) or 3 (1440x721)
    
    // 验证skip_connections是否有效
    if (!skip_connections) {
        fengwu_eprintf( "ERROR: decoder_forward - skip_connections is NULL\n");
        return;
    }
    
    for (int i = 0; i < 6; i++) {
        if (!skip_connections[i]) {
            fengwu_eprintf( "ERROR: decoder_forward - skip_connections[%d] is NULL\n", i);
            return;
        }
        for (int j = 0; j < num_enc_stages; j++) {
            if (!skip_connections[i][j]) {
                fengwu_eprintf( "ERROR: decoder_forward - skip_connections[%d][%d] is NULL\n", i, j);
                return;
            }
        }
    }
    
    int64_t B = input->shape[0];
    int64_t H = input->shape[1];
    int64_t W = input->shape[2];
    int64_t C_in = input->shape[3];  // 1152
    int64_t L = H * W;
    
    // 1. Linear projection: 从权重形状推导输出维度
    // 128x256: 1152 -> 1152 (6 * 192)
    // 1440x721: 1152 -> 2304 (6 * 384)
    int64_t proj_out_dim = decoder->proj_weight->shape[1];  // 从权重推导
    int64_t proj_shape[] = {B, H, W, proj_out_dim};
    Tensor* proj_out = tensor_create_hbm(proj_shape, 4, DTYPE_FP32, ctx->numa_node);
    if (!proj_out) {
        fengwu_eprintf( "ERROR: decoder_forward failed to allocate proj_out [%ld, %ld, %ld, %ld] (e.g. OOM for 1440x721)\n",
                (long)B, (long)H, (long)W, (long)proj_out_dim);
        return;
    }
    
    int64_t BL = B * L;
    int64_t matmul_shape_a[] = {BL, C_in};
    int64_t matmul_shape_b[] = {C_in, proj_out_dim};
    int64_t matmul_shape_c[] = {BL, proj_out_dim};
    
    Tensor temp_a = {(void*)input->data, matmul_shape_a, NULL, 2, DTYPE_FP32, BL * C_in, -1, 0};
    Tensor temp_b = {(void*)decoder->proj_weight->data, matmul_shape_b, NULL, 2, DTYPE_FP32, C_in * proj_out_dim, -1, 0};
    Tensor temp_c = {proj_out->data, matmul_shape_c, NULL, 2, DTYPE_FP32, BL * proj_out_dim, -1, 0};
    
    TIMING_START("decoder_forward::proj_matmul");
    op_matmul(&temp_a, &temp_b, &temp_c, ctx);
    TIMING_END("decoder_forward::proj_matmul");
    
    // 添加bias (如果有)
    // 使用double累加提高精度，减少累计误差
    // 优化：使用循环展开提高性能
    if (decoder->proj_bias) {
        TIMING_START("decoder_forward::proj_bias");
        const float* bias_data = (const float*)decoder->proj_bias->data;
        float* proj_data = (float*)proj_out->data;
        
        #pragma omp parallel for num_threads(ctx->num_threads)
        for (int64_t i = 0; i < BL; i++) {
            float* row = proj_data + i * proj_out_dim;
            for (int64_t j = 0; j < proj_out_dim; j++) {
                row[j] += bias_data[j];
            }
        }
        TIMING_END("decoder_forward::proj_bias");
    }
    
    // 2. Split成6个decoder，每个decoder的输入维度从proj_out_dim推导
    // 128x256: 1152 / 6 = 192
    // 1440x721: 2304 / 6 = 384
    int64_t decoder_input_dim = proj_out_dim / 6;
    Tensor** decoder_inputs = (Tensor**)fengwu_malloc_hbm(6 * sizeof(Tensor*));
    if (!decoder_inputs) {
        fengwu_eprintf( "ERROR: decoder_forward failed to allocate decoder_inputs array\n");
        tensor_destroy(proj_out);
        return;
    }
    
    // 优化：使用更高效的 split 方式
    TIMING_START("decoder_forward::split");
    for (int i = 0; i < 6; i++) {
        int64_t split_shape[] = {B, H, W, decoder_input_dim};
        decoder_inputs[i] = tensor_create_hbm(split_shape, 4, DTYPE_FP32, ctx->numa_node);
        if (!decoder_inputs[i]) {
            fengwu_eprintf( "ERROR: decoder_forward failed to allocate decoder_inputs[%d]\n", i);
            for (int j = 0; j < i; j++) tensor_destroy(decoder_inputs[j]);
            fengwu_free(decoder_inputs);
            tensor_destroy(proj_out);
            return;
        }
        
        float* src = (float*)proj_out->data;
        float* dst = (float*)decoder_inputs[i]->data;
        int64_t channel_offset = i * decoder_input_dim;
        
        // 优化：使用 memcpy 批量复制
        #pragma omp parallel for num_threads(ctx->num_threads)
        for (int64_t l = 0; l < BL; l++) {
            memcpy(&dst[l * decoder_input_dim], 
                   &src[l * proj_out_dim + channel_offset], 
                   decoder_input_dim * sizeof(float));
        }
    }
    TIMING_END("decoder_forward::split");
    
    // 提前释放 proj_out，split 已完成数据拷贝
    tensor_destroy(proj_out);
    proj_out = NULL;
    
    // 3. 每个decoder独立处理
    Tensor** decoder_outputs = (Tensor**)fengwu_malloc_hbm(6 * sizeof(Tensor*));
    int32_t outchans_list[] = {8, 26, 26, 26, 26, 26};
    
    for (int i = 0; i < 6; i++) {
        
        // 声明所有需要的变量（在goto标签之前）
        Tensor* concat_1 = NULL;
        Tensor* reduced_1 = NULL;
        Tensor* current_1 = NULL;
        Tensor* expanded_1 = NULL;
        Tensor* concat_2 = NULL;
        Tensor* reduced_2 = NULL;
        Tensor* current_2 = NULL;
        Tensor* nchw = NULL;
        
        // ========== Layer_up Stage 0 ==========
        
        // Concat with skip connection from 最后一个encoder stage
        // 128x256: [B,H,W,192] + [B,H,W,192] -> 384;  1440x721: [B,H,W,384] + [B,H,W,384] -> 768
        int skip_idx_0 = num_enc_stages - 1;
        
        // 检查skip_connections[i][skip_idx_0]是否存在
        if (!skip_connections[i] || !skip_connections[i][skip_idx_0]) {
            fengwu_printf("ERROR: Decoder %d - skip_connections[%d] is NULL\n", i, skip_idx_0);
            fflush(stdout);
            continue;
        }
        
        // 优化：融合 Concat + Linear，避免创建中间张量
        // 直接在 Linear 计算时从两个源读取数据
        
        int64_t skip_channels_0 = skip_connections[i][skip_idx_0]->shape[3];
        int64_t concat_in_dim_0 = decoder_input_dim + skip_channels_0;
        
        // 验证权重维度是否匹配
        if (decoder->layers[i].concat_linear_weight[0]->shape[0] != concat_in_dim_0) {
            fengwu_printf("WARNING: Decoder %d Stage 0 - weight input dim %ld != expected concat dim %ld\n", 
                   i, decoder->layers[i].concat_linear_weight[0]->shape[0], concat_in_dim_0);
        }
        
        // 直接创建输出张量，跳过 concat 中间张量
        int64_t linear_out_dim_0 = decoder->layers[i].concat_linear_weight[0]->shape[1];
        int64_t reduced_shape_0[] = {B, H, W, linear_out_dim_0};
        Tensor* reduced_0 = tensor_create_hbm(reduced_shape_0, 4, DTYPE_FP32, ctx->numa_node);
        
        if (!reduced_0) {
            fengwu_printf("ERROR: Failed to create reduced_0 for decoder %d\n", i);
            fflush(stdout);
            continue;
        }
        
        // 优化：创建临时 concat 张量用于 matmul
        // 使用优化的 concat 方式：一次性复制
        int64_t concat_shape_0[] = {B, H, W, concat_in_dim_0};
        Tensor* concat_0 = tensor_create_hbm(concat_shape_0, 4, DTYPE_FP32, ctx->numa_node);
        
        if (!concat_0) {
            fengwu_printf("ERROR: Failed to create concat_0 for decoder %d\n", i);
            fflush(stdout);
            tensor_destroy(reduced_0);
            continue;
        }
        
        // 优化的 concat：使用向量化友好的循环
        float* concat_data_0 = (float*)concat_0->data;
        const float* dec_data = (const float*)decoder_inputs[i]->data;
        
#if defined(USE_FP16_GEMM)
        // skip 以 FP16 存储，解压后使用
        Tensor* skip_fp32_0 = tensor_expand_fp16_to_fp32(skip_connections[i][skip_idx_0], 0);
        const float* skip_data_0 = skip_fp32_0 ? (const float*)skip_fp32_0->data : NULL;
#else
        const float* skip_data_0 = (const float*)skip_connections[i][skip_idx_0]->data;
#endif
        
        TIMING_START("decoder_forward::stage0_concat");
        #pragma omp parallel for num_threads(ctx->num_threads)
        for (int64_t l = 0; l < BL; l++) {
            // 批量复制，比逐元素复制快
            memcpy(&concat_data_0[l * concat_in_dim_0], 
                   &dec_data[l * decoder_input_dim], 
                   decoder_input_dim * sizeof(float));
            memcpy(&concat_data_0[l * concat_in_dim_0 + decoder_input_dim], 
                   &skip_data_0[l * skip_channels_0], 
                   skip_channels_0 * sizeof(float));
        }
        TIMING_END("decoder_forward::stage0_concat");
        
#if defined(USE_FP16_GEMM)
        if (skip_fp32_0) { tensor_destroy(skip_fp32_0); skip_fp32_0 = NULL; }
#endif
        
        // 提前释放 decoder_inputs[i] 和 skip_connections stage 0，concat 已完成
        tensor_destroy(decoder_inputs[i]);
        decoder_inputs[i] = NULL;
        tensor_destroy(skip_connections[i][skip_idx_0]);
        skip_connections[i][skip_idx_0] = NULL;
        
        int64_t matmul_a_0[] = {BL, concat_in_dim_0};
        int64_t matmul_b_0[] = {concat_in_dim_0, linear_out_dim_0};
        int64_t matmul_c_0[] = {BL, linear_out_dim_0};
        
        Tensor temp_concat_a_0 = {concat_0->data, matmul_a_0, NULL, 2, DTYPE_FP32, BL * concat_in_dim_0, -1, 0};
        Tensor temp_concat_b_0 = {(void*)decoder->layers[i].concat_linear_weight[0]->data, matmul_b_0, NULL, 2, DTYPE_FP32, concat_in_dim_0 * linear_out_dim_0, -1, 0};
        Tensor temp_concat_c_0 = {reduced_0->data, matmul_c_0, NULL, 2, DTYPE_FP32, BL * linear_out_dim_0, -1, 0};
        
        TIMING_START("decoder_forward::stage0_linear");
        op_matmul(&temp_concat_a_0, &temp_concat_b_0, &temp_concat_c_0, ctx);
        TIMING_END("decoder_forward::stage0_linear");
        
        // 立即释放 concat_0，减少内存占用
        tensor_destroy(concat_0);
        concat_0 = NULL;
        
        // 添加concat_linear_bias[0]（优化：循环展开）
        if (decoder->layers[i].concat_linear_bias[0]) {
            TIMING_START("decoder_forward::stage0_bias");
            const float* bias_data = (const float*)decoder->layers[i].concat_linear_bias[0]->data;
            float* reduced_data = (float*)reduced_0->data;
            
            #pragma omp parallel for num_threads(ctx->num_threads)
            for (int64_t l = 0; l < BL; l++) {
                for (int64_t c = 0; c < linear_out_dim_0; c++) {
                    reduced_data[l * linear_out_dim_0 + c] += bias_data[c];
                }
            }
            TIMING_END("decoder_forward::stage0_bias");
        }
        
        // Transformer blocks (depth=2, dim=linear_out_dim_0)（双缓冲复用）
        {
            Tensor* dec0_buf = tensor_create_hbm(reduced_0->shape, reduced_0->ndim, DTYPE_FP32, ctx->numa_node);
            // block 0: reduced_0 -> dec0_buf
            TIMING_START("decoder_forward::swin_block_forward");
            swin_block_forward(&decoder->layers[i].blocks[0], reduced_0, dec0_buf, ctx);
            TIMING_END("decoder_forward::swin_block_forward");
            // block 1: dec0_buf -> reduced_0（复用）
            TIMING_START("decoder_forward::swin_block_forward");
            swin_block_forward(&decoder->layers[i].blocks[1], dec0_buf, reduced_0, ctx);
            TIMING_END("decoder_forward::swin_block_forward");
            tensor_destroy(dec0_buf);
        }
        
        // Patch Expand: upsample后通道数减半
        // 128x256: [B, H, W, 192] -> [B, 2*H, 2*W, 96]
        // 1440x721: [B, H, W, 384] -> [B, 2*H, 2*W, 192]
        int64_t expand_out_dim_0 = linear_out_dim_0 / 2;
        int64_t expand_shape_0[] = {B, 2*H, 2*W, expand_out_dim_0};
        Tensor* expanded_0 = tensor_create_hbm(expand_shape_0, 4, DTYPE_FP32, ctx->numa_node);
        TIMING_START("decoder_forward::patch_expand_forward");
        patch_expand_forward(decoder->layers[i].upsample[0], reduced_0, expanded_0, ctx);
        TIMING_END("decoder_forward::patch_expand_forward");
        // 释放 reduced_0，patch_expand 已完成
        tensor_destroy(reduced_0);
        reduced_0 = NULL;
        
        // ========== Layer_up Stage 1 ==========
        // 首先检查skip_connections[i][num_enc_stages-2]是否存在
        int skip_idx_1 = num_enc_stages - 2;
        if (skip_idx_1 < 0 || skip_connections[i][skip_idx_1] == NULL) {
            // 跳过第二个stage，直接使用expanded_0作为输出
            current_1 = expanded_0;
            goto skip_stage_1;
        }
        
        // 只检查空间维度是否匹配；通道数动态获取
        if (skip_connections[i][skip_idx_1]->shape[0] != B ||
            skip_connections[i][skip_idx_1]->shape[1] != 2*H ||
            skip_connections[i][skip_idx_1]->shape[2] != 2*W) {
            current_1 = expanded_0;
            goto skip_stage_1;
        }
        
        int64_t skip_channels_1 = skip_connections[i][skip_idx_1]->shape[3];
        int64_t concat_in_dim_1 = expand_out_dim_0 + skip_channels_1;  // 128x256: 96+96=192; 1440x721: 96+96=192
        // 若有权重，需与权重维度一致（避免越界）
        if (decoder->layers[i].concat_linear_weight[1] != NULL) {
            int64_t w_in = decoder->layers[i].concat_linear_weight[1]->shape[0];
            int64_t w_out = decoder->layers[i].concat_linear_weight[1]->shape[1];
            if (w_in != concat_in_dim_1) {
                fengwu_printf("WARNING: Decoder %d Stage 1 - weight input dim %ld != expected concat dim %ld, skipping stage 1\n",
                       i, w_in, concat_in_dim_1);
                current_1 = expanded_0;
                goto skip_stage_1;
            }
        }
        
        // [B, 2*H, 2*W, 96] + [B, 2*H, 2*W, skip_channels_1] -> [B, 2*H, 2*W, concat_in_dim_1]
        int64_t BL_expanded = B * (2*H) * (2*W);
        int64_t concat_shape_1[] = {B, 2*H, 2*W, concat_in_dim_1};
        concat_1 = tensor_create_hbm(concat_shape_1, 4, DTYPE_FP32, ctx->numa_node);
        
        if (!concat_1 || !concat_1->data) {
            fengwu_printf("ERROR: Failed to create concat_1 tensor!\n");
            fflush(stdout);
            current_1 = expanded_0;
            goto skip_stage_1;
        }
        
        float* concat_data_1 = (float*)concat_1->data;
        const float* expanded_data = (const float*)expanded_0->data;
        
#if defined(USE_FP16_GEMM)
        Tensor* skip_fp32_1 = tensor_expand_fp16_to_fp32(skip_connections[i][skip_idx_1], 0);
        const float* skip_data_1 = skip_fp32_1 ? (const float*)skip_fp32_1->data : NULL;
#else
        const float* skip_data_1 = (const float*)skip_connections[i][skip_idx_1]->data;
#endif
        
        TIMING_START("decoder_forward::stage1_concat");
        #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
        for (int64_t l = 0; l < BL_expanded; l++) {
            memcpy(&concat_data_1[l * concat_in_dim_1], &expanded_data[l * expand_out_dim_0], expand_out_dim_0 * sizeof(float));
            memcpy(&concat_data_1[l * concat_in_dim_1 + expand_out_dim_0], &skip_data_1[l * skip_channels_1], (size_t)skip_channels_1 * sizeof(float));
        }
        TIMING_END("decoder_forward::stage1_concat");
        
#if defined(USE_FP16_GEMM)
        if (skip_fp32_1) { tensor_destroy(skip_fp32_1); skip_fp32_1 = NULL; }
#endif
        
        // 提前释放 expanded_0 和 skip_connections stage 1，concat 已完成
        tensor_destroy(expanded_0);
        expanded_0 = NULL;
        tensor_destroy(skip_connections[i][skip_idx_1]);
        skip_connections[i][skip_idx_1] = NULL;
        
        // Linear: concat_in_dim_1 -> expand_out_dim_0 (concat_back_dim[1])
        int64_t linear_out_dim_1 = decoder->layers[i].concat_linear_weight[1]->shape[1];  // 从权重推导
        int64_t reduced_shape_1[] = {B, 2*H, 2*W, linear_out_dim_1};
        reduced_1 = tensor_create_hbm(reduced_shape_1, 4, DTYPE_FP32, ctx->numa_node);
        
        if (!reduced_1 || !reduced_1->data) {
            fengwu_printf("ERROR: Failed to create reduced_1 tensor!\n");
            fflush(stdout);
            tensor_destroy(concat_1);
            current_1 = expanded_0;
            goto skip_stage_1;
        }
        
        if (decoder->layers[i].concat_linear_weight[1] != NULL) {
            int64_t matmul_a_1[] = {BL_expanded, concat_in_dim_1};
            int64_t matmul_b_1[] = {concat_in_dim_1, linear_out_dim_1};
            int64_t matmul_c_1[] = {BL_expanded, linear_out_dim_1};
            
            Tensor temp_concat_a_1 = {concat_1->data, matmul_a_1, NULL, 2, DTYPE_FP32, BL_expanded * (size_t)concat_in_dim_1, -1, 0};
            Tensor temp_concat_b_1 = {(void*)decoder->layers[i].concat_linear_weight[1]->data, matmul_b_1, NULL, 2, DTYPE_FP32, (size_t)concat_in_dim_1 * linear_out_dim_1, -1, 0};
            Tensor temp_concat_c_1 = {reduced_1->data, matmul_c_1, NULL, 2, DTYPE_FP32, BL_expanded * linear_out_dim_1, -1, 0};
            
            TIMING_START("decoder_forward::stage1_linear");
            op_matmul(&temp_concat_a_1, &temp_concat_b_1, &temp_concat_c_1, ctx);
            TIMING_END("decoder_forward::stage1_linear");
            
            // 提前释放 concat_1，matmul 已完成
            tensor_destroy(concat_1);
            concat_1 = NULL;
            
            if (decoder->layers[i].concat_linear_bias[1]) {
                const float* bias_data = (const float*)decoder->layers[i].concat_linear_bias[1]->data;
                float* reduced_data = (float*)reduced_1->data;
                
                #pragma omp parallel for num_threads(ctx->num_threads)
                for (int64_t l = 0; l < BL_expanded; l++) {
                    for (int64_t c = 0; c < linear_out_dim_1; c++) {
                        reduced_data[l * linear_out_dim_1 + c] += bias_data[c];
                    }
                }
            }
        } else {
            // 无权重时简单平均
            float* reduced_data = (float*)reduced_1->data;
            const float* concat_data_src = (const float*)concat_1->data;
            
            #pragma omp parallel for num_threads(ctx->num_threads)
            for (int64_t l = 0; l < BL_expanded; l++) {
                for (int64_t c = 0; c < linear_out_dim_1; c++) {
                    if (skip_channels_1 >= linear_out_dim_1)
                        reduced_data[l * linear_out_dim_1 + c] = (concat_data_src[l * concat_in_dim_1 + c] + concat_data_src[l * concat_in_dim_1 + linear_out_dim_1 + c]) * 0.5f;
                    else
                        reduced_data[l * linear_out_dim_1 + c] = concat_data_src[l * concat_in_dim_1 + c];
                }
            }
            
            // 提前释放 concat_1，数据已拷贝到 reduced_1
            tensor_destroy(concat_1);
            concat_1 = NULL;
        }
        
        // Transformer blocks (depth=2, dim=linear_out_dim_1)（双缓冲复用）
        {
            Tensor* dec1_buf = tensor_create_hbm(reduced_1->shape, reduced_1->ndim, DTYPE_FP32, ctx->numa_node);
            if (!dec1_buf || !dec1_buf->data) {
                fengwu_printf("ERROR: Failed to create dec1_buf for stage 1 double buffer!\n");
                fflush(stdout);
                current_1 = reduced_1;
            } else {
                // block 2: reduced_1 -> dec1_buf
                TIMING_START("decoder_forward::swin_block_forward");
                swin_block_forward(&decoder->layers[i].blocks[2], reduced_1, dec1_buf, ctx);
                TIMING_END("decoder_forward::swin_block_forward");
                // block 3: dec1_buf -> reduced_1（复用）
                TIMING_START("decoder_forward::swin_block_forward");
                swin_block_forward(&decoder->layers[i].blocks[3], dec1_buf, reduced_1, ctx);
                TIMING_END("decoder_forward::swin_block_forward");
                tensor_destroy(dec1_buf);
                current_1 = reduced_1;
            }
        }
        
        // PatchExpand for Stage 1 (仅当num_enc_stages >= 3时，即1440x721)
        if (num_enc_stages >= 3 && decoder->layers[i].num_upsample >= 2) {
            int64_t curr1_h = current_1->shape[1];
            int64_t curr1_w = current_1->shape[2];
            int64_t curr1_c = current_1->shape[3];
            int64_t expand_out_dim_1 = curr1_c / 2;
            int64_t expanded_shape_1[] = {B, curr1_h * 2, curr1_w * 2, expand_out_dim_1};
            expanded_1 = tensor_create_hbm(expanded_shape_1, 4, DTYPE_FP32, ctx->numa_node);
            
            if (!expanded_1 || !expanded_1->data) {
                fengwu_printf("ERROR: Failed to create expanded_1 tensor for Stage 1 PatchExpand!\n");
                fflush(stdout);
                expanded_1 = current_1;
            } else {
                if (decoder->layers[i].upsample[1]) {
                    TIMING_START("decoder_forward::patch_expand_forward");
                    patch_expand_forward(decoder->layers[i].upsample[1], current_1, expanded_1, ctx);
                    TIMING_END("decoder_forward::patch_expand_forward");
                    // 释放 reduced_1，PatchExpand 已完成
                    tensor_destroy(reduced_1);
                    reduced_1 = NULL;
                } else {
                    fengwu_printf("WARNING: Decoder %d - upsample[1] not available\n", i);
                    fflush(stdout);
                    tensor_destroy(expanded_1);
                    expanded_1 = current_1;
                }
            }
        } else {
            // 128x256: Stage 1是最后一个stage，不需要PatchExpand
            expanded_1 = current_1;
        }
        
        // 清理concat_1和reduced_1
        if (concat_1) tensor_destroy(concat_1);
        if (reduced_1 && expanded_1 != reduced_1) {
            tensor_destroy(reduced_1);
        }
        
    skip_stage_1:
        // 在goto标签后添加空语句
        ;
        
        // ========== Layer_up Stage 2 (仅用于1440x721，num_enc_stages=3) ==========
        // Python: Layer 2 (最后一层) 没有PatchExpand
        // 只执行 concat + linear + blocks，不执行PatchExpand
        
        // 对于128x256 (num_enc_stages=2)，直接使用expanded_1作为current_2
        // 对于1440x721 (num_enc_stages=3)，执行stage 2的concat+linear+blocks（无PatchExpand）
        if (num_enc_stages < 3) {
            current_2 = expanded_1;
            goto skip_stage_2;
        }
        
        // Stage 2: concat + linear + blocks (无PatchExpand)
        // 使用skip[0] (最浅层的encoder输出)
        int skip_idx_2 = 0;
        
        if (skip_connections[i][skip_idx_2] == NULL) {
            current_2 = expanded_1;
            goto skip_stage_2;
        }
        
        int64_t exp1_h = expanded_1->shape[1];
        int64_t exp1_w = expanded_1->shape[2];
        int64_t exp1_c = expanded_1->shape[3];
        
        // 检查skip connection维度是否匹配
        if (skip_connections[i][skip_idx_2]->shape[0] != B ||
            skip_connections[i][skip_idx_2]->shape[1] != exp1_h ||
            skip_connections[i][skip_idx_2]->shape[2] != exp1_w) {
            current_2 = expanded_1;
            goto skip_stage_2;
        }
        
        int64_t skip_channels_2 = skip_connections[i][skip_idx_2]->shape[3];
        int64_t concat_in_dim_2 = exp1_c + skip_channels_2;  // 1440x721: 96+96=192
        
        // Concat
        int64_t BL_exp1 = B * exp1_h * exp1_w;
        int64_t concat_shape_2[] = {B, exp1_h, exp1_w, concat_in_dim_2};
        concat_2 = tensor_create_hbm(concat_shape_2, 4, DTYPE_FP32, ctx->numa_node);
        
        if (!concat_2 || !concat_2->data) {
            fengwu_printf("ERROR: Failed to create concat_2 tensor for stage 2!\n");
            fflush(stdout);
            current_2 = expanded_1;
            goto skip_stage_2;
        }
        
        float* concat_data_2 = (float*)concat_2->data;
        const float* exp1_data = (const float*)expanded_1->data;
        
#if defined(USE_FP16_GEMM)
        Tensor* skip_fp32_2 = tensor_expand_fp16_to_fp32(skip_connections[i][skip_idx_2], 0);
        const float* skip_data_2 = skip_fp32_2 ? (const float*)skip_fp32_2->data : NULL;
#else
        const float* skip_data_2 = (const float*)skip_connections[i][skip_idx_2]->data;
#endif
        
        TIMING_START("decoder_forward::stage2_concat");
        #pragma omp parallel for schedule(static) num_threads(ctx->num_threads)
        for (int64_t l = 0; l < BL_exp1; l++) {
            memcpy(&concat_data_2[l * concat_in_dim_2], &exp1_data[l * exp1_c], exp1_c * sizeof(float));
            memcpy(&concat_data_2[l * concat_in_dim_2 + exp1_c], &skip_data_2[l * skip_channels_2], skip_channels_2 * sizeof(float));
        }
        TIMING_END("decoder_forward::stage2_concat");
        
#if defined(USE_FP16_GEMM)
        if (skip_fp32_2) { tensor_destroy(skip_fp32_2); skip_fp32_2 = NULL; }
#endif
        
        // 提前释放 expanded_1 和 skip_connections stage 2，concat 已完成
        tensor_destroy(expanded_1);
        expanded_1 = NULL;
        tensor_destroy(skip_connections[i][skip_idx_2]);
        skip_connections[i][skip_idx_2] = NULL;
        
        // Linear
        if (decoder->layers[i].concat_linear_weight[2] == NULL) {
            fengwu_printf("ERROR: Decoder %d - concat_linear_weight[2] is NULL!\n", i);
            fflush(stdout);
            tensor_destroy(concat_2);
            concat_2 = NULL;
            current_2 = NULL;
            goto skip_stage_2;
        }
        
        int64_t linear_out_dim_2 = decoder->layers[i].concat_linear_weight[2]->shape[1];
        int64_t reduced_shape_2[] = {B, exp1_h, exp1_w, linear_out_dim_2};
        reduced_2 = tensor_create_hbm(reduced_shape_2, 4, DTYPE_FP32, ctx->numa_node);
        
        if (!reduced_2 || !reduced_2->data) {
            fengwu_printf("ERROR: Failed to create reduced_2 tensor for stage 2!\n");
            fflush(stdout);
            tensor_destroy(concat_2);
            concat_2 = NULL;
            current_2 = NULL;
            goto skip_stage_2;
        }
        
        int64_t matmul_a_2[] = {BL_exp1, concat_in_dim_2};
        int64_t matmul_b_2[] = {concat_in_dim_2, linear_out_dim_2};
        int64_t matmul_c_2[] = {BL_exp1, linear_out_dim_2};
        
        Tensor temp_concat_a_2 = {concat_2->data, matmul_a_2, NULL, 2, DTYPE_FP32, BL_exp1 * concat_in_dim_2, -1, 0};
        Tensor temp_concat_b_2 = {(void*)decoder->layers[i].concat_linear_weight[2]->data, matmul_b_2, NULL, 2, DTYPE_FP32, concat_in_dim_2 * linear_out_dim_2, -1, 0};
        Tensor temp_concat_c_2 = {reduced_2->data, matmul_c_2, NULL, 2, DTYPE_FP32, BL_exp1 * linear_out_dim_2, -1, 0};
        
        TIMING_START("decoder_forward::stage2_linear");
        op_matmul(&temp_concat_a_2, &temp_concat_b_2, &temp_concat_c_2, ctx);
        TIMING_END("decoder_forward::stage2_linear");
        
        // 提前释放 concat_2，matmul 已完成
        tensor_destroy(concat_2);
        concat_2 = NULL;
        
        // 添加bias
        if (decoder->layers[i].concat_linear_bias[2]) {
            const float* bias_data = (const float*)decoder->layers[i].concat_linear_bias[2]->data;
            float* reduced_data = (float*)reduced_2->data;
            
            #pragma omp parallel for num_threads(ctx->num_threads)
            for (int64_t l = 0; l < BL_exp1; l++) {
                for (int64_t c = 0; c < linear_out_dim_2; c++) {
                    reduced_data[l * linear_out_dim_2 + c] += bias_data[c];
                }
            }
        }
        
        // Transformer blocks (depth=2, dim=linear_out_dim_2)（双缓冲复用）
        {
            Tensor* dec2_buf = tensor_create_hbm(reduced_2->shape, reduced_2->ndim, DTYPE_FP32, ctx->numa_node);
            if (!dec2_buf || !dec2_buf->data) {
                fengwu_printf("ERROR: Failed to create dec2_buf for stage 2 double buffer!\n");
                fflush(stdout);
                current_2 = reduced_2;
            } else {
                // block 4: reduced_2 -> dec2_buf
                TIMING_START("decoder_forward::swin_block_forward");
                swin_block_forward(&decoder->layers[i].blocks[4], reduced_2, dec2_buf, ctx);
                TIMING_END("decoder_forward::swin_block_forward");
                // block 5: dec2_buf -> reduced_2（复用）
                TIMING_START("decoder_forward::swin_block_forward");
                swin_block_forward(&decoder->layers[i].blocks[5], dec2_buf, reduced_2, ctx);
                TIMING_END("decoder_forward::swin_block_forward");
                tensor_destroy(dec2_buf);
                current_2 = reduced_2;
            }
        }
        // 清理（concat_2 已提前释放）
        if (concat_2) tensor_destroy(concat_2);
    
    skip_stage_2:
        // 在goto标签后添加空语句
        ;
        
        // 添加norm_up层 (Python版本: self.norm_up = norm_layer(self.embed_dim))
        
        // 检查decoder是否有norm_up参数
        if (decoder->layers[i].norm_up_gamma && decoder->layers[i].norm_up_beta) {
            Tensor* normed = tensor_create_hbm(current_2->shape, current_2->ndim, DTYPE_FP32, ctx->numa_node);
            TIMING_START("decoder_forward::norm_up");
            op_layer_norm(current_2, decoder->layers[i].norm_up_gamma, decoder->layers[i].norm_up_beta, normed, 1e-6f, ctx);
            TIMING_END("decoder_forward::norm_up");
            
            // 释放 current_2（双缓冲后 current_2 就是 reduced_2 或 reduced_1/expanded_1）
            if (current_2) {
                tensor_destroy(current_2);
                // 同步 reduced_2 指针，避免末尾重复释放
                if (current_2 == reduced_2) reduced_2 = NULL;
            }
            
            current_2 = normed;
        } else {
            //fengwu_printf("WARNING: Decoder %d - norm_up weights not loaded, skipping\n", i);
        }
        
        // Python版本的Transformer_Decoder输出是[B, 64, 128, 48] (128x256) 或 [B, 240, 720, 24] (1440x721)
        // 然后通过ConvTranspose2d(kernel_size=patch_size, stride=stride)上采样
        // 128x256: kernel_size=[2,2], stride=[2,2] → [B, 128, 256, outchans]
        // 1440x721: kernel_size=[3,2], stride=[2,2] → [B, 721, 1440, outchans]
        //   计算: out_h = (240-1)*2+3 = 481 (错误！应该是721)
        //   这说明Python实现中可能有额外的处理或我的理解有误
        //   实际上decoder_kernel_h/w参数应该传入patch_size而不是decoder_kernel_size
        
        // 先转换为NCHW格式
        // 注意：current_2的实际尺寸取决于num_enc_stages
        // 对于128x256 (num_enc_stages=2): current_2来自stage 1的expand，尺寸为[B, 2*H, 2*W, 96]
        // 对于1440x721 (num_enc_stages=3): current_2来自stage 2的expand，尺寸为[B, curr1_h*2, curr1_w*2, 48]
        // 正确的计算应该基于current_2的实际shape
        int64_t nchw_h = current_2->shape[1];
        int64_t nchw_w = current_2->shape[2];
        int64_t nchw_c = current_2->shape[3];
        {
            int64_t nchw_shape[] = {B, nchw_c, nchw_h, nchw_w};
            nchw = tensor_create_hbm(nchw_shape, 4, DTYPE_FP32, ctx->numa_node);
        }
        
        const float* curr_data = (const float*)current_2->data;
        float* nchw_data = (float*)nchw->data;
        
        // 使用静态调度确保确定性执行顺序，避免并行导致的元素位置偏移
        TIMING_START("decoder_forward::nhwc_to_nchw");
        #pragma omp parallel for collapse(3) schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B; b++) {
            for (int64_t h = 0; h < nchw_h; h++) {
                for (int64_t w = 0; w < nchw_w; w++) {
                    for (int64_t c = 0; c < nchw_c; c++) {
                        int64_t src_idx = ((b * nchw_h + h) * nchw_w + w) * nchw_c + c;
                        int64_t dst_idx = ((b * nchw_c + c) * nchw_h + h) * nchw_w + w;
                        nchw_data[dst_idx] = curr_data[src_idx];
                    }
                }
            }
        }
        TIMING_END("decoder_forward::nhwc_to_nchw");
        
        // 使用ConvTranspose2d进行上采样 + 通道投影
        // 输入: [B, nchw_c, nchw_h, nchw_w]
        // 输出: [B, outchans, out_h, out_w]
        // PyTorch ConvTranspose2d输出尺寸公式（padding=0, dilation=1, output_padding=0）:
        // H_out = (H_in - 1) × stride - 2 × padding + dilation × (kernel_size - 1) + output_padding + 1
        //      = (H_in - 1) × stride + kernel_size
        // 注意：这里需要+1，因为PyTorch的公式中包含+1项
        // PyTorch ConvTranspose2d输出尺寸公式（padding=0, dilation=1, output_padding=0）:
        // H_out = (H_in - 1) × stride - 2 × padding + dilation × (kernel_size - 1) + output_padding + 1
        //      = (H_in - 1) × stride + kernel_size
        int64_t out_h = (nchw_h - 1) * decoder_stride_h + decoder_kernel_h;
        int64_t out_w = (nchw_w - 1) * decoder_stride_w + decoder_kernel_w;
                
        int64_t final_shape[] = {B, outchans_list[i], out_h, out_w};
        decoder_outputs[i] = tensor_create_hbm(final_shape, 4, DTYPE_FP32, ctx->numa_node);
        
        // 实现ConvTranspose2d
        if (decoder->final_proj_weights && decoder->final_proj_weights[i]) {
            TIMING_START("decoder_forward::conv_transpose2d");

#if defined(CONVO)
            // 调用conv.c中的op_conv_transpose2d算子
            // nchw: [B, nchw_c, nchw_h, nchw_w] (已经是NCHW格式)
            // weight: [in_channels, out_channels, kernel_h, kernel_w]
            // bias: [out_channels] (可选)
            // output: [B, outchans, out_h, out_w]
            const Tensor* bias_tensor = (decoder->final_proj_biases && decoder->final_proj_biases[i]) ?
                                         decoder->final_proj_biases[i] : NULL;
            op_conv_transpose2d(nchw, decoder->final_proj_weights[i], bias_tensor,
                                decoder_outputs[i],
                                decoder_stride_h, decoder_stride_w,
                                0, 0,  // padding = 0
                                ctx);
#else
            // 通用ConvTranspose2d手搓实现 (支持任意kernel_size和stride)
            // 对于ConvTranspose2d，输出位置(oh, ow)由以下方式计算：
            // 对于每个输入位置(ih, iw)和kernel位置(kh, kw)，它贡献到输出位置(oh, ow)
            // 其中 oh = ih * stride_h + kh, ow = iw * stride_w + kw

            float* out_data = (float*)decoder_outputs[i]->data;
            const float* weight_data = (const float*)decoder->final_proj_weights[i]->data;
            const float* bias_data = decoder->final_proj_biases && decoder->final_proj_biases[i] ?
                                     (const float*)decoder->final_proj_biases[i]->data : NULL;

            int64_t out_channels = outchans_list[i];
            int64_t in_channels = nchw_c;  // 动态获取，128x256为96，1440x721为96（实际是96，不是48）
            int64_t in_h = nchw_h;
            int64_t in_w = nchw_w;

            // 初始化输出为bias（如果有）
            if (bias_data) {
                #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
                for (int64_t b = 0; b < B; b++) {
                    for (int64_t oc = 0; oc < out_channels; oc++) {
                        for (int64_t hw = 0; hw < out_h * out_w; hw++) {
                            out_data[(b * out_channels + oc) * out_h * out_w + hw] = bias_data[oc];
                        }
                    }
                }
            } else {
                memset(out_data, 0, B * out_channels * out_h * out_w * sizeof(float));
            }

            // ConvTranspose2d计算
            // weight shape: [in_channels, out_channels, kernel_h, kernel_w]
            // PyTorch ConvTranspose2d实现：对于每个输入位置(ih, iw)和kernel位置(kh, kw)，
            // 输出位置为: oh = ih * stride_h + kh, ow = iw * stride_w + kw (当padding=0时)
            // 使用按输入位置循环的方式，与PyTorch的实现保持一致
            #pragma omp parallel for collapse(3) schedule(static) num_threads(ctx->num_threads)
            for (int64_t b = 0; b < B; b++) {
                for (int64_t ic = 0; ic < in_channels; ic++) {
                    for (int64_t ih = 0; ih < in_h; ih++) {
                        for (int64_t iw = 0; iw < in_w; iw++) {
                            int64_t in_idx = ((b * in_channels + ic) * in_h + ih) * in_w + iw;
                            float in_val = nchw_data[in_idx];

                            // 对于每个kernel位置，计算输出位置并累加
                            for (int32_t kh = 0; kh < decoder_kernel_h; kh++) {
                                for (int32_t kw = 0; kw < decoder_kernel_w; kw++) {
                                    int64_t oh = ih * decoder_stride_h + kh;
                                    int64_t ow = iw * decoder_stride_w + kw;

                                    // 检查输出位置是否有效
                                    if (oh >= 0 && oh < out_h && ow >= 0 && ow < out_w) {
                                        // 对所有输出通道累加
                                        for (int64_t oc = 0; oc < out_channels; oc++) {
                                            // weight索引: [ic, oc, kh, kw]
                                            int64_t weight_idx = ((ic * out_channels + oc) * decoder_kernel_h + kh) * decoder_kernel_w + kw;
                                            int64_t out_idx = ((b * out_channels + oc) * out_h + oh) * out_w + ow;

                                            // 使用原子操作避免竞态条件（当kernel_size > stride时会有重叠）
                                            #pragma omp atomic
                                            out_data[out_idx] += in_val * weight_data[weight_idx];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
#endif

            TIMING_END("decoder_forward::conv_transpose2d");
            
        } else {
            TIMING_START("decoder_forward::conv_transpose2d_simple");
            // 如果没有权重，使用简化版本（基于stride和kernel_size的通用上采样）
            float* out_data = (float*)decoder_outputs[i]->data;
            int64_t out_channels = outchans_list[i];
            int64_t copy_channels = (out_channels < 96) ? out_channels : 96;
            
            // 简单上采样+复制前几个通道
            // 对于每个输入位置(ih, iw)，复制到输出的stride_h x stride_w区域
            #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
            for (int64_t b = 0; b < B; b++) {
                for (int64_t c = 0; c < copy_channels; c++) {
                    for (int64_t ih = 0; ih < nchw_h; ih++) {
                        for (int64_t iw = 0; iw < nchw_w; iw++) {
                            float val = nchw_data[((b * nchw_c + c) * nchw_h + ih) * nchw_w + iw];
                            // 复制到stride_h x stride_w的区域
                            for (int32_t kh = 0; kh < decoder_kernel_h; kh++) {
                                for (int32_t kw = 0; kw < decoder_kernel_w; kw++) {
                                    int64_t oh = ih * decoder_stride_h + kh;
                                    int64_t ow = iw * decoder_stride_w + kw;
                                    if (oh < out_h && ow < out_w) {
                                        out_data[((b * out_channels + c) * out_h + oh) * out_w + ow] = val;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            
            // 如果输出通道数大于nchw_c，剩余通道填充0
            if (out_channels > nchw_c) {
                #pragma omp parallel for collapse(2) num_threads(ctx->num_threads)
                for (int64_t b = 0; b < B; b++) {
                    for (int64_t c = nchw_c; c < out_channels; c++) {
                        for (int64_t hw = 0; hw < out_h * out_w; hw++) {
                            out_data[(b * out_channels + c) * out_h * out_w + hw] = 0.0f;
                        }
                    }
                }
            }
            TIMING_END("decoder_forward::conv_transpose2d_simple");
        }
        
        // 清理中间结果
        if (concat_0) {
            tensor_destroy(concat_0);
        }
        if (reduced_0) {
            tensor_destroy(reduced_0);
        }
        if (expanded_0) {
            tensor_destroy(expanded_0);
        }
        // current_1, reduced_1, expanded_1已经在前面的逻辑中处理
        // current_2在norm_up之后被替换为normed，原来的current_2已经被释放
        // 最后释放current_2（即normed）
        if (current_2) {
            tensor_destroy(current_2);
        }
        if (nchw) {
            tensor_destroy(nchw);
        }
        
    }
    
    // 4. 按照Python版本的方式重新组织输出
    // Python版本：将每个decoder的输出分成mean和std两部分，然后分别concat
    // out_data_mean_list.append(out_data[:, :out_data.shape[1]//2])
    // out_data_std_list.append(out_data[:, out_data.shape[1]//2:])
    // out_data = torch.cat((out_data_mean, out_data_std), dim=1)
    
    float* out_data = (float*)output->data;
    
    TIMING_START("decoder_forward::output_merge");
    // 先拷贝所有mean部分（每个decoder输出的前一半通道）
    int64_t mean_channel_offset = 0;
    int64_t output_channels = output->shape[1];
    int64_t output_h = output->shape[2];
    int64_t output_w = output->shape[3];
    int64_t output_spatial_size = output_h * output_w;
    
    for (int i = 0; i < 6; i++) {
        const float* dec_out_data = (const float*)decoder_outputs[i]->data;
        int64_t total_channels = outchans_list[i];
        int64_t mean_channels = total_channels / 2;  // 前一半
        
        // 获取该decoder输出的实际尺寸
        int64_t dec_h = decoder_outputs[i]->shape[2];
        int64_t dec_w = decoder_outputs[i]->shape[3];
        int64_t dec_spatial_size = dec_h * dec_w;
        
        // 验证空间维度是否匹配
        if (dec_h != output_h || dec_w != output_w) {
            fengwu_eprintf( "ERROR: Decoder %d output spatial size [%ld, %ld] != expected [%ld, %ld]\n",
                    i, dec_h, dec_w, output_h, output_w);
            continue;
        }
        
        // 使用静态调度确保确定性执行顺序
        // 输出格式是NCHW: [B, C, H, W]
        #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B; b++) {
            for (int64_t c = 0; c < mean_channels; c++) {
                const float* src_ptr = &dec_out_data[(b * total_channels + c) * dec_spatial_size];
                int64_t dst_c = mean_channel_offset + c;
                float* dst_ptr = &out_data[(b * output_channels + dst_c) * output_spatial_size];
                memcpy(dst_ptr, src_ptr, dec_spatial_size * sizeof(float));
            }
        }
        
        mean_channel_offset += mean_channels;
    }
    
    // 再拷贝所有std部分（每个decoder输出的后一半通道）
    int64_t std_channel_offset = mean_channel_offset;  // std从mean之后开始
    for (int i = 0; i < 6; i++) {
        const float* dec_out_data = (const float*)decoder_outputs[i]->data;
        int64_t total_channels = outchans_list[i];
        int64_t mean_channels = total_channels / 2;  // 前一半
        int64_t std_channels = total_channels - mean_channels;  // 后一半
        
        // 获取该decoder输出的实际尺寸
        int64_t dec_h = decoder_outputs[i]->shape[2];
        int64_t dec_w = decoder_outputs[i]->shape[3];
        int64_t dec_spatial_size = dec_h * dec_w;
        
        // 验证空间维度是否匹配
        if (dec_h != output_h || dec_w != output_w) {
            fengwu_eprintf( "ERROR: Decoder %d output spatial size [%ld, %ld] != expected [%ld, %ld]\n",
                    i, dec_h, dec_w, output_h, output_w);
            continue;
        }
        
        // 使用静态调度确保确定性执行顺序
        // 输出格式是NCHW: [B, C, H, W]
        #pragma omp parallel for collapse(2) schedule(static) num_threads(ctx->num_threads)
        for (int64_t b = 0; b < B; b++) {
            for (int64_t c = 0; c < std_channels; c++) {
                const float* src_ptr = &dec_out_data[(b * total_channels + mean_channels + c) * dec_spatial_size];
                int64_t dst_c = std_channel_offset + c;
                float* dst_ptr = &out_data[(b * output_channels + dst_c) * output_spatial_size];
                memcpy(dst_ptr, src_ptr, dec_spatial_size * sizeof(float));
            }
        }
        
        std_channel_offset += std_channels;
    }
    TIMING_END("decoder_forward::output_merge");
    
    // 清理（已提前释放的指针为 NULL，安全跳过）
    if (proj_out) tensor_destroy(proj_out);
    for (int i = 0; i < 6; i++) {
        if (decoder_inputs[i]) tensor_destroy(decoder_inputs[i]);
        tensor_destroy(decoder_outputs[i]);
    }
    fengwu_free(decoder_inputs);
    fengwu_free(decoder_outputs);
    TIMING_FUNC_END();
}


// 从文件加载归一化参数 (mean和std)
int model_load_normalization(FengWuModel* model, const char* mean_file, const char* std_file) {
    if (!model || !mean_file || !std_file) {
        fengwu_eprintf( "ERROR: Invalid arguments to model_load_normalization\n");
        return -1;
    }
    
    // 分配内存（如果还没有分配）
    if (!model->mean) {
        model->mean = (float*)fengwu_malloc(model->in_channels * sizeof(float));
        if (!model->mean) {
            fengwu_eprintf( "ERROR: Failed to allocate memory for mean\n");
            return -1;
        }
    }
    
    if (!model->std) {
        model->std = (float*)fengwu_malloc(model->in_channels * sizeof(float));
        if (!model->std) {
            fengwu_eprintf( "ERROR: Failed to allocate memory for std\n");
            return -1;
        }
    }
    
    // 尝试从numpy文件加载
    FILE* mean_fp = fopen(mean_file, "rb");
    FILE* std_fp = fopen(std_file, "rb");
    
    if (!mean_fp || !std_fp) {
        fengwu_eprintf( "WARNING: Cannot open normalization files, using default values\n");
        for (int i = 0; i < model->in_channels; i++) {
            model->mean[i] = 0.0f;
            model->std[i] = 1.0f;
        }
        if (mean_fp) fclose(mean_fp);
        if (std_fp) fclose(std_fp);
        return 0;  // 返回0表示使用了默认值
    }
    
    // 解析numpy文件格式
    // NPY格式: magic (6) + major (1) + minor (1) + header_len (2 or 4) + header + data
    unsigned char magic[6];
    unsigned char major, minor;
    
    // 读取mean文件的header
    if (fread(magic, 1, 6, mean_fp) != 6) {
        fengwu_eprintf( "ERROR: Failed to read numpy magic number from mean file\n");
        fclose(mean_fp);
        fclose(std_fp);
        return -1;
    }
    
    if (fread(&major, 1, 1, mean_fp) != 1 || fread(&minor, 1, 1, mean_fp) != 1) {
        fengwu_eprintf( "ERROR: Failed to read numpy version from mean file\n");
        fclose(mean_fp);
        fclose(std_fp);
        return -1;
    }
    
    uint32_t header_len_mean;
    if (major == 1) {
        uint16_t len16;
        if (fread(&len16, sizeof(uint16_t), 1, mean_fp) != 1) {
            fengwu_eprintf( "ERROR: Failed to read header length from mean file\n");
            fclose(mean_fp);
            fclose(std_fp);
            return -1;
        }
        header_len_mean = len16;
    } else {
        if (fread(&header_len_mean, sizeof(uint32_t), 1, mean_fp) != 1) {
            fengwu_eprintf( "ERROR: Failed to read header length from mean file\n");
            fclose(mean_fp);
            fclose(std_fp);
            return -1;
        }
    }
    
    // 跳过header，定位到数据开始位置
    fseek(mean_fp, 6 + 1 + 1 + (major == 1 ? 2 : 4) + header_len_mean, SEEK_SET);
    
    // 读取std文件的header
    if (fread(magic, 1, 6, std_fp) != 6) {
        fengwu_eprintf( "ERROR: Failed to read numpy magic number from std file\n");
        fclose(mean_fp);
        fclose(std_fp);
        return -1;
    }
    
    if (fread(&major, 1, 1, std_fp) != 1 || fread(&minor, 1, 1, std_fp) != 1) {
        fengwu_eprintf( "ERROR: Failed to read numpy version from std file\n");
        fclose(mean_fp);
        fclose(std_fp);
        return -1;
    }
    
    uint32_t header_len_std;
    if (major == 1) {
        uint16_t len16;
        if (fread(&len16, sizeof(uint16_t), 1, std_fp) != 1) {
            fengwu_eprintf( "ERROR: Failed to read header length from std file\n");
            fclose(mean_fp);
            fclose(std_fp);
            return -1;
        }
        header_len_std = len16;
    } else {
        if (fread(&header_len_std, sizeof(uint32_t), 1, std_fp) != 1) {
            fengwu_eprintf( "ERROR: Failed to read header length from std file\n");
            fclose(mean_fp);
            fclose(std_fp);
            return -1;
        }
    }
    
    // 跳过header，定位到数据开始位置
    fseek(std_fp, 6 + 1 + 1 + (major == 1 ? 2 : 4) + header_len_std, SEEK_SET);
    
    // 获取文件大小以确定数据类型和维度
    fseek(mean_fp, 0, SEEK_END);
    long mean_file_size = ftell(mean_fp);
    fseek(mean_fp, 6 + 1 + 1 + (major == 1 ? 2 : 4) + header_len_mean, SEEK_SET);
    
    fseek(std_fp, 0, SEEK_END);
    long std_file_size = ftell(std_fp);
    fseek(std_fp, 6 + 1 + 1 + (major == 1 ? 2 : 4) + header_len_std, SEEK_SET);
    
    // 计算数据部分的大小
    long mean_data_size = mean_file_size - (6 + 1 + 1 + (major == 1 ? 2 : 4) + header_len_mean);
    long std_data_size = std_file_size - (6 + 1 + 1 + (major == 1 ? 2 : 4) + header_len_std);
    
    int spatial_size = model->img_size[0] * model->img_size[1];
    
    // 判断数据类型和维度
    // float32: 4字节, float64: 8字节
    int is_1d_f32 = (mean_data_size == model->in_channels * 4);
    int is_1d_f64 = (mean_data_size == model->in_channels * 8);
    int is_3d_f32 = (mean_data_size == model->in_channels * spatial_size * 4);
    int is_3d_f64 = (mean_data_size == model->in_channels * spatial_size * 8);
    
    if (is_1d_f32) {
        // 1D float32数组: 直接读取C个值
        for (int c = 0; c < model->in_channels; c++) {
            if (fread(&model->mean[c], sizeof(float), 1, mean_fp) != 1) {
                fengwu_eprintf( "ERROR: Failed to read mean value for channel %d\n", c);
                fclose(mean_fp);
                fclose(std_fp);
                return -1;
            }
        }
        
        fseek(std_fp, 6 + 1 + 1 + (major == 1 ? 2 : 4) + header_len_std, SEEK_SET);
        for (int c = 0; c < model->in_channels; c++) {
            if (fread(&model->std[c], sizeof(float), 1, std_fp) != 1) {
                fengwu_eprintf( "ERROR: Failed to read std value for channel %d\n", c);
                fclose(mean_fp);
                fclose(std_fp);
                return -1;
            }
        }
    } else if (is_1d_f64) {
        // 1D float64数组: 读取并转换为float32
        for (int c = 0; c < model->in_channels; c++) {
            double val;
            if (fread(&val, sizeof(double), 1, mean_fp) != 1) {
                fengwu_eprintf( "ERROR: Failed to read mean value for channel %d\n", c);
                fclose(mean_fp);
                fclose(std_fp);
                return -1;
            }
            model->mean[c] = (float)val;
        }
        
        fseek(std_fp, 6 + 1 + 1 + (major == 1 ? 2 : 4) + header_len_std, SEEK_SET);
        for (int c = 0; c < model->in_channels; c++) {
            double val;
            if (fread(&val, sizeof(double), 1, std_fp) != 1) {
                fengwu_eprintf( "ERROR: Failed to read std value for channel %d\n", c);
                fclose(mean_fp);
                fclose(std_fp);
                return -1;
            }
            model->std[c] = (float)val;
        }
    } else if (is_3d_f32) {
        // 3D float32数组: 读取每个通道的第一个值，然后跳过重复值
        for (int c = 0; c < model->in_channels; c++) {
            if (fread(&model->mean[c], sizeof(float), 1, mean_fp) != 1) {
                fengwu_eprintf( "ERROR: Failed to read mean value for channel %d\n", c);
                fclose(mean_fp);
                fclose(std_fp);
                return -1;
            }
            
            // 跳过该通道剩余的重复值
            if (c < model->in_channels - 1) {
                fseek(mean_fp, (spatial_size - 1) * sizeof(float), SEEK_CUR);
            }
        }
        
        fseek(std_fp, 6 + 1 + 1 + (major == 1 ? 2 : 4) + header_len_std, SEEK_SET);
        for (int c = 0; c < model->in_channels; c++) {
            if (fread(&model->std[c], sizeof(float), 1, std_fp) != 1) {
                fengwu_eprintf( "ERROR: Failed to read std value for channel %d\n", c);
                fclose(mean_fp);
                fclose(std_fp);
                return -1;
            }
            
            // 跳过该通道剩余的重复值
            if (c < model->in_channels - 1) {
                fseek(std_fp, (spatial_size - 1) * sizeof(float), SEEK_CUR);
            }
        }
    } else if (is_3d_f64) {
        // 3D float64数组: 读取每个通道的第一个值，转换为float32，然后跳过重复值
        for (int c = 0; c < model->in_channels; c++) {
            double val;
            if (fread(&val, sizeof(double), 1, mean_fp) != 1) {
                fengwu_eprintf( "ERROR: Failed to read mean value for channel %d\n", c);
                fclose(mean_fp);
                fclose(std_fp);
                return -1;
            }
            model->mean[c] = (float)val;
            
            // 跳过该通道剩余的重复值
            if (c < model->in_channels - 1) {
                fseek(mean_fp, (spatial_size - 1) * sizeof(double), SEEK_CUR);
            }
        }
        
        fseek(std_fp, 6 + 1 + 1 + (major == 1 ? 2 : 4) + header_len_std, SEEK_SET);
        for (int c = 0; c < model->in_channels; c++) {
            double val;
            if (fread(&val, sizeof(double), 1, std_fp) != 1) {
                fengwu_eprintf( "ERROR: Failed to read std value for channel %d\n", c);
                fclose(mean_fp);
                fclose(std_fp);
                return -1;
            }
            model->std[c] = (float)val;
            
            // 跳过该通道剩余的重复值
            if (c < model->in_channels - 1) {
                fseek(std_fp, (spatial_size - 1) * sizeof(double), SEEK_CUR);
            }
        }
    } else {
        fengwu_eprintf( "ERROR: Unexpected numpy array size. Expected 1D [%d] or 3D [%d, %d, %d]\n",
                model->in_channels, model->in_channels, model->img_size[0], model->img_size[1]);
        fengwu_eprintf( "  Mean file data size: %ld bytes\n", mean_data_size);
        fengwu_eprintf( "  Expected sizes:\n");
        fengwu_eprintf( "    1D float32: %d bytes\n", model->in_channels * 4);
        fengwu_eprintf( "    1D float64: %d bytes\n", model->in_channels * 8);
        fengwu_eprintf( "    3D float32: %d bytes\n", model->in_channels * spatial_size * 4);
        fengwu_eprintf( "    3D float64: %d bytes\n", model->in_channels * spatial_size * 8);
        fclose(mean_fp);
        fclose(std_fp);
        return -1;
    }
    
    fclose(mean_fp);
    fclose(std_fp);
    
    fengwu_printf("Normalization parameters loaded successfully\n");
    fengwu_printf("  Mean range: [%.6f, %.6f]\n", model->mean[0], model->mean[model->in_channels-1]);
    fengwu_printf("  Std range: [%.6f, %.6f]\n", model->std[0], model->std[model->in_channels-1]);
    
    return 0;
}

// ===================== FP16 混合精度权重转换 =====================

// 转换单个 WindowAttnBlock 的权重为 FP16（使用 HBM 加速 sgemm/shgemm 访问）
static void convert_block_weights_to_fp16(WindowAttnBlock* block) {
    if (!block) return;
    
    // 转换 qkv_weight
    if (block->qkv_weight && !block->qkv_weight_fp16) {
        block->qkv_weight_fp16 = alloc_and_convert_fp32_to_fp16(
            (const float*)block->qkv_weight->data,
            block->qkv_weight->size, 0
        );
        // FP16 副本已建立，释放 FP32 原始版本节省内存
        if (block->qkv_weight_fp16) {
            tensor_destroy(block->qkv_weight);
            block->qkv_weight = NULL;
        }
    }
    
    // 转换 proj_weight
    if (block->proj_weight && !block->proj_weight_fp16) {
        block->proj_weight_fp16 = alloc_and_convert_fp32_to_fp16(
            (const float*)block->proj_weight->data,
            block->proj_weight->size, 0
        );
        // FP16 副本已建立，释放 FP32 原始版本节省内存
        if (block->proj_weight_fp16) {
            tensor_destroy(block->proj_weight);
            block->proj_weight = NULL;
        }
    }
    
    // 转换 MLP fc1_weight_T
    MLP* mlp = &block->mlp;
    if (mlp->fc1_weight_T && !mlp->fc1_weight_T_fp16) {
        mlp->fc1_weight_T_fp16 = alloc_and_convert_fp32_to_fp16(
            (const float*)mlp->fc1_weight_T->data,
            mlp->fc1_weight_T->size, 0
        );
        if (mlp->fc1_weight_T_fp16) {
            tensor_destroy(mlp->fc1_weight_T);
            mlp->fc1_weight_T = NULL;
            // fc1_weight 原始版本也可释放（预转置后不再需要）
            if (mlp->fc1_weight) {
                tensor_destroy(mlp->fc1_weight);
                mlp->fc1_weight = NULL;
            }
        }
    }
    
    // 转换 MLP fc2_weight_T
    if (mlp->fc2_weight_T && !mlp->fc2_weight_T_fp16) {
        mlp->fc2_weight_T_fp16 = alloc_and_convert_fp32_to_fp16(
            (const float*)mlp->fc2_weight_T->data,
            mlp->fc2_weight_T->size, 0
        );
        if (mlp->fc2_weight_T_fp16) {
            tensor_destroy(mlp->fc2_weight_T);
            mlp->fc2_weight_T = NULL;
            // fc2_weight 原始版本也可释放
            if (mlp->fc2_weight) {
                tensor_destroy(mlp->fc2_weight);
                mlp->fc2_weight = NULL;
            }
        }
    }
}

// 释放单个 WindowAttnBlock 的 FP16 权重
static void free_block_fp16_weights(WindowAttnBlock* block) {
    if (!block) return;
    
    if (block->qkv_weight_fp16) {
        free_fp16_buffer(block->qkv_weight_fp16);
        block->qkv_weight_fp16 = NULL;
    }
    if (block->proj_weight_fp16) {
        free_fp16_buffer(block->proj_weight_fp16);
        block->proj_weight_fp16 = NULL;
    }
    // 释放 MLP FP16 权重
    MLP* mlp = &block->mlp;
    if (mlp->fc1_weight_T_fp16) {
        free_fp16_buffer(mlp->fc1_weight_T_fp16);
        mlp->fc1_weight_T_fp16 = NULL;
    }
    if (mlp->fc2_weight_T_fp16) {
        free_fp16_buffer(mlp->fc2_weight_T_fp16);
        mlp->fc2_weight_T_fp16 = NULL;
    }
}

void model_convert_weights_to_fp16(FengWuModel* model) {
    if (!model) return;
    
    fengwu_printf("Converting model weights to FP16 for mixed-precision computation...\n");
    
    size_t total_fp16_bytes = 0;
    int total_weights = 0;
    
    // 1. 转换 Encoder 权重
    for (int i = 0; i < model->encoder.num_layers; i++) {
        TransformerEncoderLayer* layer = &model->encoder.layers[i];
        for (int j = 0; j < layer->depth; j++) {
            WindowAttnBlock* block = &layer->blocks[j];
            // 统计在 convert 之前（convert 会 destroy FP32，置 NULL）
            size_t qkv_sz = block->qkv_weight ? block->qkv_weight->size : 0;
            size_t proj_sz = block->proj_weight ? block->proj_weight->size : 0;
            size_t fc1_sz = block->mlp.fc1_weight_T ? block->mlp.fc1_weight_T->size : 0;
            size_t fc2_sz = block->mlp.fc2_weight_T ? block->mlp.fc2_weight_T->size : 0;
            convert_block_weights_to_fp16(block);
            if (block->qkv_weight_fp16) { total_fp16_bytes += qkv_sz * 2; total_weights++; }
            if (block->proj_weight_fp16) { total_fp16_bytes += proj_sz * 2; total_weights++; }
            if (block->mlp.fc1_weight_T_fp16) { total_fp16_bytes += fc1_sz * 2; total_weights++; }
            if (block->mlp.fc2_weight_T_fp16) { total_fp16_bytes += fc2_sz * 2; total_weights++; }
        }
    }
    
    // 2. 转换 LG Net 权重
    for (int i = 0; i < model->lg_net.num_layers; i++) {
        WindowAttnBlock* block = &model->lg_net.layers[i];
        size_t qkv_sz = block->qkv_weight ? block->qkv_weight->size : 0;
        size_t proj_sz = block->proj_weight ? block->proj_weight->size : 0;
        size_t fc1_sz = block->mlp.fc1_weight_T ? block->mlp.fc1_weight_T->size : 0;
        size_t fc2_sz = block->mlp.fc2_weight_T ? block->mlp.fc2_weight_T->size : 0;
        convert_block_weights_to_fp16(block);
        if (block->qkv_weight_fp16) { total_fp16_bytes += qkv_sz * 2; total_weights++; }
        if (block->proj_weight_fp16) { total_fp16_bytes += proj_sz * 2; total_weights++; }
        if (block->mlp.fc1_weight_T_fp16) { total_fp16_bytes += fc1_sz * 2; total_weights++; }
        if (block->mlp.fc2_weight_T_fp16) { total_fp16_bytes += fc2_sz * 2; total_weights++; }
    }
    
    // 3. 转换 Decoder 权重
    // 注意：decoder 每层实际有 2 * num_enc_stages 个 blocks，而不是 layer->depth
    int total_blocks_per_decoder = 2 * model->num_enc_stages;
    for (int i = 0; i < model->decoder.num_layers; i++) {
        TransformerDecoderLayer* layer = &model->decoder.layers[i];
        for (int j = 0; j < total_blocks_per_decoder; j++) {
            WindowAttnBlock* block = &layer->blocks[j];
            size_t qkv_sz = block->qkv_weight ? block->qkv_weight->size : 0;
            size_t proj_sz = block->proj_weight ? block->proj_weight->size : 0;
            size_t fc1_sz = block->mlp.fc1_weight_T ? block->mlp.fc1_weight_T->size : 0;
            size_t fc2_sz = block->mlp.fc2_weight_T ? block->mlp.fc2_weight_T->size : 0;
            convert_block_weights_to_fp16(block);
            if (block->qkv_weight_fp16) { total_fp16_bytes += qkv_sz * 2; total_weights++; }
            if (block->proj_weight_fp16) { total_fp16_bytes += proj_sz * 2; total_weights++; }
            if (block->mlp.fc1_weight_T_fp16) { total_fp16_bytes += fc1_sz * 2; total_weights++; }
            if (block->mlp.fc2_weight_T_fp16) { total_fp16_bytes += fc2_sz * 2; total_weights++; }
        }
    }
    
    fengwu_printf("FP16 weight conversion complete:\n");
    fengwu_printf("  Total weights converted: %d\n", total_weights);
    fengwu_printf("  FP16 memory usage: %.2f MB\n", total_fp16_bytes / (1024.0 * 1024.0));
}

void model_free_fp16_weights(FengWuModel* model) {
    if (!model) return;
    
    // 1. 释放 Encoder FP16 权重
    for (int i = 0; i < model->encoder.num_layers; i++) {
        TransformerEncoderLayer* layer = &model->encoder.layers[i];
        for (int j = 0; j < layer->depth; j++) {
            free_block_fp16_weights(&layer->blocks[j]);
        }
    }
    
    // 2. 释放 LG Net FP16 权重
    for (int i = 0; i < model->lg_net.num_layers; i++) {
        free_block_fp16_weights(&model->lg_net.layers[i]);
    }
    
    // 3. 释放 Decoder FP16 权重
    // 注意：decoder 每层实际有 2 * num_enc_stages 个 blocks，而不是 layer->depth
    int total_blocks_per_decoder = 2 * model->num_enc_stages;
    for (int i = 0; i < model->decoder.num_layers; i++) {
        TransformerDecoderLayer* layer = &model->decoder.layers[i];
        for (int j = 0; j < total_blocks_per_decoder; j++) {
            free_block_fp16_weights(&layer->blocks[j]);
        }
    }
}
