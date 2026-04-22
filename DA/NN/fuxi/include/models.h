#ifndef MODELS_H
#define MODELS_H

#include "module_base.h"
#include <iostream>
#include <optional>
#include "naive_conv_deconv.h"
#include <cmath>

// class Identity : public ModuleBase {
// public:
//     Identity(std::string name, DataController *dc, PrimitiveFactory *pf) : ModuleBase(name, dc, pf) {}

//     dnnl::memory forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) override {
        
//     }
// };

// ATTENTION: for sake of convenience, we require most input/output settings of constructors to be
// MEMORY DESCRIPTORS rather than INTEGERS

// Memory use: 100-102
class LayerNorm : public ModuleBase {
public:
    // Use elementwise_affine = True
    LayerNorm(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
        dnnl::memory::desc input_md, dnnl::memory::desc output_md, float eps = 1e-6,
        bool elementwise_affine = false);

    void forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) override;
private:
    bool elementwise_affine_;

    // memories
    dnnl::memory weights_;
    dnnl::memory::desc weights_f32_md_;
    dnnl::memory::desc input_f32_md_;
    dnnl::memory::desc output_f32_md_;

    // primitives
    dnnl::reorder reorder_weight_;
    dnnl::reorder reorder_input_;
    dnnl::reorder reorder_output_;
    dnnl::layer_normalization_forward layer_norm_;
};

// 100-102
class Conv2d : public ModuleBase {
public:
    Conv2d(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc input_md, dnnl::memory::desc output_md,
    int stride, int padding);

    void forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) override;
private:
    int stride_;
    int padding_;

    dnnl::memory weights_;
    dnnl::memory bias_;

    reorder *reorder_input_ = nullptr;
    reorder *reorder_weights_ = nullptr;
    reorder *reorder_output_ = nullptr;
    
    memory::desc weights_matmul_md_;
    memory weights_matmul_;

    memory::desc im2col_md_;
    memory::desc matmul_output_md_;
    memory::desc workspace_md_;
};


// This is implemented for both PatchEmbed and CubeEmbed
// The only difference of PatchEmbed and CubeEmbed is, the latter uses in_frames
// Due to the inconvenience of using 5-dim tensors in oneDNN, the latter is ignored for now

// Memory use: 100-103
class PatchEmbed : public ModuleBase {
public:
    // LayerNorm is already preset in the module
    PatchEmbed(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc input_md, dnnl::memory::desc output_md,
    int patch_size = 4);

    void forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) override;    

private:

    memory::desc middle_md_;
    memory::desc middle_out_md_;
    memory::desc norm_out_md_;

    dnnl::reorder reorder_middle_;

    Conv2d *input_proj_;
    LayerNorm *norm_;
};

// 5D n t c h w to 4D n h w c
// Memory use: 100-103
class CubeEmbed : public ModuleBase {
public:
    // LayerNorm is already preset in the module
    CubeEmbed(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    dnnl::memory::desc input_md, dnnl::memory::desc output_md,
    int patch_size = 4);

    void forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) override;    

private:
    memory::desc middle_md_;
    memory::desc middle_out_md_;
    memory::desc input_md_4D_;
    memory::desc norm_out_md_;

    dnnl::reorder reorder_middle_;

    Conv2d *input_proj_;
    LayerNorm *norm_;
};

// 2D - 2D
// Memory use: 100-102
class Linear : public ModuleBase {
public:
    Linear(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
        dnnl::memory::desc input_md, memory::desc output_md, bool bias);

    void forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) override;    

private:
    bool use_bias_;
    int row_count_;
    int in_dim_;
    int out_dim_;
    memory::desc input_plain_md_;
    memory::desc output_plain_md_;
    memory::desc weights_plain_md_;
    memory weights_;
    memory bias_;
    memory weights_reshaped_;
    memory bias_reshaped_;

    DataReorderPack weights_drp_;
    DataReorderPack bias_drp_;
    matmul prim_;
    matmul::primitive_desc prim_pd_;

    reorder *reorder_input_ = nullptr;
    reorder *reorder_weights_ = nullptr;
    reorder *reorder_output_ = nullptr;
};

// 2D - 2D
// Memory use: 100-104
class SwiGLU_FFN : public ModuleBase {
public:
    SwiGLU_FFN(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
        dnnl::memory::desc inout_md, int hidden_dim = -1, int multiple_of = 256);

    void forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) override;    

private:

    memory w1_;
    memory w2_;
    memory w3_;
    memory::desc w1_out_md_;
    int row_count_;
    int dim_;
    int hidden_dim_;
};


// Memory use: 100-106
class TimestepEmbed : public ModuleBase {
public:
    TimestepEmbed(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
        dnnl::memory::desc input_md, memory::desc output_md, int frequency = 256, bool periodic = false);

    void forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) override; 
private:
    int frequency_;
    bool is_periodic_;
    int max_period_ = 10000;

    Linear *mlp1_;
    Linear *mlp2_;
    eltwise_forward mlp_silu_;
    reorder reorder_input_;
    reorder reorder_middle_;
    
    memory::desc input_f32_md_;
    memory::desc middle_f32_md_;
    memory omega_;
    memory::desc middle_md_;
    // memory::desc middle_2_md_;
};

// 4D - 4D, nhwc, embed: 1D
// Memory use: 100-104
class AdaLN : public ModuleBase {
public:
    AdaLN(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
        dnnl::memory::desc inout_md, memory::desc embed_md);

    void forward(memory &input, memory &output, memory &embed, stream &stream);
private:
    LayerNorm *norm_;
    eltwise_forward silu_;
    Linear *linear_;
    memory::desc embed_output_md_;
    memory::desc scale_shift_md_;
    // memory scale_;
    // memory shift_;
    memory one_;
    binary scale_add_1_;
    binary scaling_;
    binary shifting_;
};

// 4D - 4D, nhwc
// Memory use: 100-102
class RMSNorm : public ModuleBase {
public:
    RMSNorm(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
        dnnl::memory::desc inout_md, float eps = 1e-6);

    void forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream) override; 

private:
    reorder reorder_input_;
    reorder reorder_output_;
    memory::desc inout_f32_md_;
    eltwise_forward square_;
    // memory input_squared_;
    memory::desc squaremean_md_;
    reduction mean_;
    memory eps_;
    binary add_;
    eltwise_forward sqrt_;
    binary div_;
    binary scaling_;
    memory weights_;
    DataReorderPack weights_drp_;
};

// 4D - 4D, nchw
// Memory use: 100
class SmoothDeconv : public ModuleBase {
public:
    SmoothDeconv(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
        dnnl::memory::desc input_md, memory::desc output_md, int kernel_size, int kernel_scale = 3,
    int stride = 1, bool bias = true);

    void forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream);
    
    memory weights_;
    memory bias_;
private:
    // deconvolution_forward deconv_;

    // memory::desc output_raw_md_;
    // memory::desc output_sliced_md_;
    DataReorderPack weights_drp_;
    DataReorderPack bias_drp_;

    // memory::desc deconv_input_md_;
    // memory::desc deconv_weights_md_;
    // memory::desc deconv_output_md_;
    // reorder *reorder_input_ = nullptr;
    // reorder *reorder_weights_ = nullptr;
    // reorder *reorder_output_ = nullptr;

    memory::desc weights_matmul_md_;
    memory::desc input_reorder_md_;
    memory::desc input_matmul_md_;
    reorder reorder_input_;
    memory weights_matmul_;
    memory::desc matmul_output_md_;
    memory::desc workspace_md_;
    matmul matmul_;
    // reorder output_slice_;
};

// 4D,nchw -> 4D,nchw
// Memory use: 100
class DoubleDeconvHead : public ModuleBase {
public:
    DoubleDeconvHead(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype,
    memory::desc input_md, memory::desc output_md, int upper_chans, int lower_chans,
    int patch_size, int kernel_scale = 3);

    void forward(dnnl::memory& input, dnnl::memory& output, dnnl::stream& stream);
private:
    SmoothDeconv *upper_head_;
    SmoothDeconv *lower_head_;
    memory::desc upper_md_;
    memory::desc lower_md_;
    // concat concat_;
};

// 3D - 3D n (hw) c
// Memory use: 100-106
class FlashAttention : public ModuleBase {
public:
    FlashAttention(std::string name, DataController *dc, MemoryManager *mm, memory::data_type dtype,
    memory::desc input_md, memory::desc output_md, bool use_mask, int n_heads = 32,
    int n_kv_heads = -1, int max_seq_len = -1, int n_windows = 1);

    void forward(memory &input, memory &output, stream &stream, memory &freqs_cos, memory &freqs_sin, memory *mask);
private:
    size_t n_heads_;
    size_t head_dim_;
    // Step #1: generate qkv
    Linear *wq_;
    Linear *wk_;
    Linear *wv_;

    // Step #6: get output
    Linear *wo_;
    memory weight_wq_;
    memory weight_wk_;
    memory weight_wv_;
    memory weight_wo_;

    // View #0: bsz, seq_len, n_heads * head_dim
    memory::desc q_md_;
    memory::desc kv_md_;
    // memory q_; 100
    // memory k_; 101
    // memory v_; 102
    // memory o_; 103

    memory::desc q_f32_md_;
    memory::desc k_f32_md_;
    // memory q_f32_; 106
    // memory k_f32_; 107

    // Step #2: reorder to f32
    reorder reorder_q1_;
    reorder reorder_k1_;

    // View #1: input for RoPE
    memory::desc q1_md_;
    memory::desc k1_md_;
    // memory q1r_;
    // memory q1i_;
    // memory k1r_;
    // memory k1i_;

    // View #2: output for RoPE (f32!)
    // memory q2r_;
    // memory q2i_;
    // memory k2r_;
    // memory k2i_;
    // memory q2_f32_; 104
    // memory k2_f32_; 105

    // Step #3: RoPE

    // Step #4： reorder back to dtype
    // reorder back to q_ and k_
    reorder reorder_q2_;
    reorder reorder_k2_;
    
    memory::desc qvo_divided_md_;
    memory::desc qvo_attn_md_;
    memory::desc qkt_md_;
    reorder reorder_qv_attn_;
    reorder reorder_o_attn_;


    // std::vector<KDNN::SoftmaxLayerFWD> softmax_;

    // View #3: view for attention calculating
    // memory::desc q3_md_;
    // memory::desc k3_md_;
    // memory::desc v3_md_;
    // memory::desc o3_md_;
    // memory::desc q3_matmul_md_;
    // memory::desc k3_matmul_md_;
    // memory::desc v3_matmul_md_;
    // memory::desc o3_matmul_md_;
    // reorder *reorder_q3_ = nullptr;
    // reorder *reorder_k3_ = nullptr;
    // reorder *reorder_qkt_ = nullptr;
    // reorder *reorder_v3_ = nullptr;
    // reorder *reorder_o3_ = nullptr;
    // memory q3_;
    // memory k3_;
    // memory v3_;
    // memory o3_;
    // memory::desc mask_md_;

    // Step #5: attention
    // matmul attn_matmul_qk_;
    // binary attn_scale_;
    // binary attn_add_mask_;
    // softmax_forward attn_softmax_;
    // matmul attn_matmul_v_;

    // memory::desc qkt_md_;
    // memory::desc qkt_matmul_md_;

    // memory qkt_; 108
    // memory rsqrt_d_;
};

// 4D - 4D, nhwc
// Memory use: 100-108
class SwinBlock : public ModuleBase {
public:
    SwinBlock(std::string name, DataController *dc, MemoryManager *mm, memory::data_type dtype,
        memory::desc input_md, memory::desc output_md, memory::desc embed_md,
        int num_heads, int window_size = 7, int shift_size = 0, int n_kv_heads = -1, int embed_dim = -1);

    void forward(memory &input, memory &output, stream &stream, memory &embed, memory &freqs_cos, memory &freqs_sin);
private:
    bool sliding_;
    bool cyclic_shift_;
    int shift_size_;

    RMSNorm *norm1_;
    RMSNorm *norm2_;

    eltwise_forward adaln_silu_;
    Linear *adaln_linear_;

    // memory embed_tmp_; 109
    reorder embed_cpy_;

    memory::desc adaln_out_md_; // 107
    memory::desc adaln_chunked_md_;
    // memory scale1_;
    // memory gate1_;
    // memory scale2_;
    // memory gate2_;

    FlashAttention *attn_;
    SwiGLU_FFN *mlp_;

    static memory *mask_;

    // Step #1 norm * (1 + scale)
    memory one_;
    binary scale_add_one_;
    binary scaling_;
    // memory x_mod_;

    // Step #2 roll & window partition
    memory::desc nw_md_;
    memory::desc ne_md_;
    memory::desc sw_md_;
    memory::desc se_md_;
    memory::desc n_rolled_md_;
    memory::desc s_rolled_md_;
    // memory x_mod_rolled_;
    concat concat_n_;
    concat concat_s_;
    memory::desc x_mod_rolled_6D_md_;
    memory::desc x_mod_windowed_6D_md_;
    memory::desc x_mod_windowed_md_;
    // memory x_mod_rolled_6D_;
    // memory x_mod_windowed_6D_;
    // memory x_mod_windowed_;
    reorder window_partition_;

    // Step #3 attention

    // Step #4 window reverse & roll back
    reorder window_reverse_;
    memory::desc n_unrolled_md_;
    memory::desc s_unrolled_md_;
    memory::desc nw_rolled_md_;
    memory::desc ne_rolled_md_;
    memory::desc sw_rolled_md_;
    memory::desc se_rolled_md_;
    concat concat_n_unroll_;
    concat concat_s_unroll_;

    // Step #5 x + gate * x_mod
    binary gating_;
    binary remcon_;
};

// input: 5D n t c h w
class Transformer : public ModuleBase {
public:
    Transformer(std::string name, DataController *dc, MemoryManager *mm, memory::data_type dtype,
    memory::desc input_md, memory::desc output_md, std::unordered_map<std::string, memory::desc> conds_mds, int in_frames = 2, int out_frames = 1,
    int hidden_dim = 1536, int upper_chans = 65, std::vector<int> image_size = {512, 512},
    int window_size = 8, int patch_size = 4, std::vector<int> depths = {}, int num_heads = 8,
    int n_kv_heads = -1, int embed_dim = -1, std::vector<std::string> embed_types = {"step", "hour", "doy"}, int embed_freq = 32);

    void forward(memory &input, memory &output, stream &stream,
    std::unordered_map<std::string, memory> conds, memory *prev_input);
    int get_in_frames() {return in_frames_;}
    int get_out_frames() {return out_frames_;}
private:
    CubeEmbed *patch_embed_;
    PatchEmbed *const_embed_;
    int in_frames_;
    int out_frames_;
    std::unordered_map<std::string, TimestepEmbed*> embeds_;

    // memory h_; 10
    // memory h0_; 11
    memory::desc h_md_;
    memory::desc h_nchw_md_;

    // memory const_embed_out_; 103
    // memory embed_; 12
    // memory embed_tmp_; 103
    binary const_add_;
    binary embed_add_;
    // memory embed_4D_;

    memory::desc const_out_md_;
    memory::desc embed_out_md_;
    memory::desc embed_4D_md_;

    memory freqs_cos_;
    memory freqs_sin_;
    // memory output_nhwc_;

    std::vector<std::string> embed_types_;
    std::vector<SwinBlock*> layers_;
    int depth_;

    bool has_const_;

    AdaLN *norm_layer_;
    DoubleDeconvHead *pred_layer_;
    binary h_add_;
    // memory h_nchw_;
    reorder reorder_output_;
};

#endif