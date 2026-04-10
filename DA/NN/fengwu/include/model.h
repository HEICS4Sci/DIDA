#ifndef FENGWU_MODEL_H
#define FENGWU_MODEL_H

#include "tensor.h"
#include "operators.h"

// ==================== 模型组件 ====================

// Patch Embedding
typedef struct {
    Tensor* weight;          // 卷积权重
    Tensor* bias;            // 偏置
    int32_t patch_size[2];   // [H, W]
    int32_t stride[2];
    int32_t embed_dim;
} PatchEmbed;

// MLP模块
typedef struct {
    Tensor* fc1_weight;
    Tensor* fc1_bias;
    Tensor* fc1_weight_T;    // 预转置的fc1权重 [in_features, hidden_features]，避免推理时重复转置
    Tensor* fc2_weight;
    Tensor* fc2_bias;
    Tensor* fc2_weight_T;    // 预转置的fc2权重 [hidden_features, in_features]，避免推理时重复转置
    // FP16 权重（用于混合精度 shgemm）
    void* fc1_weight_T_fp16; // fc1_weight_T 的 FP16 版本 [in_features, hidden_features]
    void* fc2_weight_T_fp16; // fc2_weight_T 的 FP16 版本 [hidden_features, in_features]
    int32_t in_features;
    int32_t hidden_features;
} MLP;

// Window Attention Block
typedef struct {
    // LayerNorm
    Tensor* norm1_gamma;
    Tensor* norm1_beta;
    
    // Attention
    Tensor* qkv_weight;
    Tensor* qkv_bias;
    Tensor* proj_weight;
    Tensor* proj_bias;
    
    // FP16 权重（用于混合精度 shgemm）
    void* qkv_weight_fp16;   // qkv_weight 的 FP16 版本
    void* proj_weight_fp16;  // proj_weight 的 FP16 版本
    
    // Relative Position Bias (Swin Transformer特有)
    Tensor* relative_position_bias_table;  // [2*Wh-1 * 2*Ww-1, num_heads]
    Tensor* relative_position_index;       // [Wh*Ww, Wh*Ww] - buffer, 不需要梯度
    
    // Attention Mask (用于shifted window)
    Tensor* attn_mask;                     // [num_windows, Wh*Ww, Wh*Ww] - buffer
    
    WindowAttnConfig attn_config;
    
    // LayerNorm
    Tensor* norm2_gamma;
    Tensor* norm2_beta;
    
    // MLP
    MLP mlp;
    
    // 配置
    int32_t dim;
    int32_t window_size[2];
    int32_t shift_size[2];
} WindowAttnBlock;

// Patch Merging (下采样)
typedef struct {
    Tensor* reduction_weight;
    Tensor* reduction_weight_T;  // 预转置的权重 [4*C, 2*C]，避免推理时重复转置
    Tensor* norm_gamma;
    Tensor* norm_beta;
    int32_t dim;
} PatchMerging;

// Patch Expand (上采样)
typedef struct {
    Tensor* expand_weight;
    Tensor* norm_gamma;
    Tensor* norm_beta;
    int32_t dim;
} PatchExpand;

// Transformer Encoder Layer
typedef struct {
    PatchEmbed patch_embed;           // Patch Embedding
    Tensor* absolute_pos_embed;       // 绝对位置编码 (可选)
    Tensor* norm_gamma;               // Encoder的norm层 (可选)
    Tensor* norm_beta;
    WindowAttnBlock* blocks;          // 多个Window Attention Block
    PatchMerging downsample[2];       // 数组 [0]用于Layer 1, [1]用于Layer 2
    int32_t depth;                    // Block数量
    int32_t dim;
} TransformerEncoderLayer;

// Transformer Decoder Layer
typedef struct {
    WindowAttnBlock* blocks;
    PatchExpand* upsample[3];         // 最多3个upsample (一个用于每个stage，除了最后一个)
    Tensor* concat_linear_weight[3];  // 三个concat层的weight (最多3个stage)
    Tensor* concat_linear_bias[3];    // 三个concat层的bias (最多3个stage)
    Tensor* norm_up_gamma;            // norm_up层 (可选)
    Tensor* norm_up_beta;
    int32_t depth;
    int32_t dim;
    int32_t num_upsample;             // 实际的upsample数量
} TransformerDecoderLayer;

// ==================== 完整模型 ====================

// Encoder网络
typedef struct {
    PatchEmbed* patch_embed;
    TransformerEncoderLayer* layers;
    Tensor* proj_weight;
    Tensor* proj_bias;
    int32_t num_layers;
    int32_t embed_dim;
    
    // 动态配置 (从 FengWuModel 传递)
    int32_t num_enc_stages;      // encoder的stage数量
    int32_t* enc_depths;         // 每个stage的block数量
    int32_t* enc_heads;          // 每个stage的head数量
    int32_t lg_net_embed_dim;    // LG网络的embed维度 (projection输出维度)
} EncoderNet;

// Decoder网络
typedef struct {
    TransformerDecoderLayer* layers;
    Tensor** final_proj_weights;  // 每个输出通道的投影 weight
    Tensor** final_proj_biases;   // 每个输出通道的投影 bias (可选)
    Tensor* proj_weight;
    Tensor* proj_bias;
    Tensor* norm_up_gamma;        // norm_up层的gamma参数 (shared across all decoders)
    Tensor* norm_up_beta;         // norm_up层的beta参数 (shared across all decoders)
    int32_t num_layers;
    int32_t num_outputs;
    int32_t embed_dim;
} DecoderNet;

// LG网络 (中间的全局Transformer)
typedef struct {
    Tensor* pos_embed;
    WindowAttnBlock* layers;
    int32_t* depths;         // 每个stage的深度, e.g., [4, 4, 4]
    int32_t num_layers;      // 总层数 (depths之和)
    int32_t num_stages;      // stage数量
    int32_t embed_dim;
} LGNet;

// FengWu完整模型
typedef struct {
    EncoderNet encoder;
    LGNet lg_net;
    DecoderNet decoder;
    
    // 归一化参数
    float* mean;
    float* std;
    
    // 模型配置
    int32_t img_size[2];      // [H, W]
    int32_t patch_size[2];    // [H, W]
    int32_t stride[2];        // [H, W]
    int32_t decoder_kernel_size[2];  // Decoder的ConvTranspose2d kernel_size [H, W]
    int32_t decoder_stride[2];       // Decoder的ConvTranspose2d stride [H, W]
    int32_t window_size[2];   // [H, W] - 动态配置
    int32_t in_channels;
    int32_t out_channels;
    
    // Encoder配置 (动态)
    int32_t* enc_depths;      // 每个stage的block数量, e.g., [2, 2] or [2, 2, 2]
    int32_t* enc_heads;       // 每个stage的head数量, e.g., [3, 6] or [3, 6, 6]
    int32_t num_enc_stages;   // encoder的stage数量 (len(enc_depths))
    int32_t use_rope;         // 0: 使用Swin相对位置偏置, 1: 使用RoPE位置编码
    
    // LG Net配置
    int32_t lg_window_mode;   // 0: "fixed" (所有stage使用相同window_size), 1: "dynamic" (stage0使用全局attention)
    
    // NUMA配置
    int32_t numa_node;        // 当前进程绑定的NUMA节点 (-1表示未绑定)
} FengWuModel;

// ==================== 模型接口 ====================

// 模型创建和销毁
FengWuModel* model_create(const char* config_file, int32_t numa_node);
void model_destroy(FengWuModel* model);

// 加载归一化参数 (mean和std)
int model_load_normalization(FengWuModel* model, const char* mean_file, const char* std_file);

// 加载权重
int model_load_weights(FengWuModel* model, const char* checkpoint_path);

// 前向推理
void model_forward(FengWuModel* model, const Tensor* input, Tensor* output);

// ==================== 组件前向函数 ====================

void patch_embed_forward(const PatchEmbed* layer, const Tensor* input, Tensor* output, OpContext* ctx);
void mlp_forward(const MLP* layer, const Tensor* input, Tensor* output, OpContext* ctx);
void window_attn_block_forward(const WindowAttnBlock* layer, const Tensor* input, Tensor* output, OpContext* ctx);
void swin_block_forward(const WindowAttnBlock* block, const Tensor* input, Tensor* output, OpContext* ctx);
void patch_merging_forward(const PatchMerging* layer, const Tensor* input, Tensor* output, OpContext* ctx);
void patch_expand_forward(const PatchExpand* layer, const Tensor* input, Tensor* output, OpContext* ctx);
void encoder_forward(const EncoderNet* encoder, const Tensor* input, Tensor* output, Tensor*** skip_connections, OpContext* ctx);
Tensor* lg_net_forward(const LGNet* net, const Tensor* input, OpContext* ctx,
                       Tensor* input_to_release);
void decoder_forward(const DecoderNet* decoder, const Tensor* input, Tensor*** skip_connections, Tensor* output, int32_t num_enc_stages, 
                    int32_t decoder_kernel_h, int32_t decoder_kernel_w,
                    int32_t decoder_stride_h, int32_t decoder_stride_w, OpContext* ctx);

// 预转置所有MLP的fc2权重，在模型加载后调用一次
void model_pretranspose_mlp_weights(FengWuModel* model);

// 预转置所有PatchMerging的reduction权重，在模型加载后调用一次
void model_pretranspose_patch_merging_weights(FengWuModel* model);

// 预计算所有WindowAttnBlock的RoPE sin/cos表，在模型加载后调用一次
void model_precompute_rope_tables(FengWuModel* model);

// ==================== FP16 混合精度支持 ====================

/**
 * 将模型中所有用于 matmul 的权重转换为 FP16
 * 用于 cblas_shgemm 混合精度计算（FP16 输入，FP32 输出）
 * 
 * 转换的权重包括：
 * - WindowAttnBlock: qkv_weight, proj_weight
 * - MLP: fc1_weight, fc2_weight, fc1_weight_T, fc2_weight_T
 * 
 * @param model 模型指针
 * @note 应在 model_load_weights 和 model_pretranspose_mlp_weights 之后调用
 */
void model_convert_weights_to_fp16(FengWuModel* model);

/**
 * 释放模型中所有 FP16 权重缓冲区
 * @param model 模型指针
 * @note 在 model_destroy 中自动调用
 */
void model_free_fp16_weights(FengWuModel* model);

#endif // FENGWU_MODEL_H
