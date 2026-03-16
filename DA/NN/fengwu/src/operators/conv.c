#include "operators.h"
#include "timing.h"
#include "arch_config.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "fengwu_log.h"

#if defined(USE_ONEDNN)
// ===================== 920F平台：oneDNN实现 =====================
#pragma message("[conv] backend: oneDNN")
#include <dnnl.h>

// 全局oneDNN引擎和流（单例模式）
static dnnl_engine_t g_conv_engine = NULL;
static dnnl_stream_t g_conv_stream = NULL;
static int g_conv_onednn_initialized = 0;

// 初始化oneDNN引擎和流
static int init_conv_onednn() {
    if (g_conv_onednn_initialized) {
        return 0;
    }
    
    dnnl_status_t status = dnnl_engine_create(&g_conv_engine, dnnl_cpu, 0);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create oneDNN engine for conv: %d\n", status);
        return -1;
    }
    
    status = dnnl_stream_create(&g_conv_stream, g_conv_engine, dnnl_stream_default_flags);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create oneDNN stream for conv: %d\n", status);
        dnnl_engine_destroy(g_conv_engine);
        g_conv_engine = NULL;
        return -1;
    }
    
    g_conv_onednn_initialized = 1;
    return 0;
}

// 清理oneDNN资源
void cleanup_conv_onednn() {
    if (g_conv_stream != NULL) {
        dnnl_stream_destroy(g_conv_stream);
        g_conv_stream = NULL;
    }
    if (g_conv_engine != NULL) {
        dnnl_engine_destroy(g_conv_engine);
        g_conv_engine = NULL;
    }
    g_conv_onednn_initialized = 0;
}

/* 主线程预热 */
void op_onednn_warmup_conv(void) {
    (void)init_conv_onednn();
}

// oneDNN卷积实现
void op_conv2d(const Tensor* input, const Tensor* weight, const Tensor* bias,
               Tensor* output, int32_t stride_h, int32_t stride_w,
               int32_t pad_h, int32_t pad_w, OpContext* ctx) {
    TIMING_FUNC_START();
    // input: [B, C_in, H, W]
    // weight: [C_out, C_in, KH, KW]
    // output: [B, C_out, H_out, W_out]
    
    // 初始化全局engine和stream
    if (init_conv_onednn() != 0) {
        fengwu_eprintf( "ERROR: Failed to initialize oneDNN for conv\n");
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    dnnl_status_t status;
    
    // 定义内存描述符 - oneDNN 3.x使用堆上分配的指针
    dnnl_memory_desc_t src_md = NULL;
    dnnl_memory_desc_t weights_md = NULL;
    dnnl_memory_desc_t bias_md = NULL;
    dnnl_memory_desc_t dst_md = NULL;
    
    dnnl_dims_t src_dims = {input->shape[0], input->shape[1], input->shape[2], input->shape[3]};
    dnnl_dims_t weights_dims = {weight->shape[0], weight->shape[1], weight->shape[2], weight->shape[3]};
    dnnl_dims_t bias_dims = {weight->shape[0]};
    dnnl_dims_t dst_dims = {output->shape[0], output->shape[1], output->shape[2], output->shape[3]};
    
    // 使用dnnl_memory_desc_create_with_tag创建memory descriptor
    // 这是oneDNN 3.x的正确API（堆上分配）
    status = dnnl_memory_desc_create_with_tag(&src_md, 4, src_dims, dnnl_f32, dnnl_nchw);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create src memory desc: %d\n", status);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    status = dnnl_memory_desc_create_with_tag(&weights_md, 4, weights_dims, dnnl_f32, dnnl_oihw);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create weights memory desc: %d\n", status);
        memset(output->data, 0, output->size * sizeof(float));
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    if (bias) {
        status = dnnl_memory_desc_create_with_tag(&bias_md, 1, bias_dims, dnnl_f32, dnnl_x);
        if (status != dnnl_success) {
            fengwu_eprintf( "ERROR: Failed to create bias memory desc: %d\n", status);
            memset(output->data, 0, output->size * sizeof(float));
            dnnl_memory_desc_destroy(weights_md);
            dnnl_memory_desc_destroy(src_md);
            return;
        }
    }
    
    status = dnnl_memory_desc_create_with_tag(&dst_md, 4, dst_dims, dnnl_f32, dnnl_nchw);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create dst memory desc: %d\n", status);
        memset(output->data, 0, output->size * sizeof(float));
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    // 创建卷积原语描述符
    dnnl_dims_t strides = {stride_h, stride_w};
    dnnl_dims_t padding_l = {pad_h, pad_w};
    dnnl_dims_t padding_r = {pad_h, pad_w};
    // oneDNN中dilation表示膨胀因子-1，所以无膨胀应该是{0,0}
    dnnl_dims_t dilation = {0, 0};
    
    // 使用正确的API：dnnl_convolution_forward_primitive_desc_create
    // 这个API直接创建primitive descriptor，并接受dilates参数
    dnnl_primitive_desc_t conv_pd;
    
    status = dnnl_convolution_forward_primitive_desc_create(
        &conv_pd,
        g_conv_engine,
        dnnl_forward_inference,
        dnnl_convolution_direct,
        src_md,          // oneDNN 3.x: 直接传递指针
        weights_md,      // oneDNN 3.x: 直接传递指针
        bias ? bias_md : NULL,  // oneDNN 3.x: 直接传递指针（可能为NULL）
        dst_md,          // oneDNN 3.x: 直接传递指针
        strides,
        dilation,  // dilates参数：0表示无膨胀
        padding_l,
        padding_r,
        NULL  // attr
    );
    
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create convolution primitive desc: %d\n", status);
        fengwu_eprintf( "  This usually means invalid arguments. Checking parameters:\n");
        fengwu_eprintf( "  - Input channels match? weight[1]=%ld should equal input[1]=%ld\n", 
                weights_dims[1], src_dims[1]);
        fengwu_eprintf( "  - Output size correct? Expected H_out=%ld, W_out=%ld\n",
                (src_dims[2] + 2*pad_h - weights_dims[2]) / stride_h + 1,
                (src_dims[3] + 2*pad_w - weights_dims[3]) / stride_w + 1);
        fengwu_eprintf( "  - Actual output: H_out=%ld, W_out=%ld\n", dst_dims[2], dst_dims[3]);
        fflush(stderr);
        // 失败时填充输出为零，避免后续访问未初始化内存导致段错误
        memset(output->data, 0, output->size * sizeof(float));
        // oneDNN 3.x: 清理堆上分配的memory descriptors
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    // 创建原语
    dnnl_primitive_t conv;
    status = dnnl_primitive_create(&conv, conv_pd);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create convolution primitive: %d\n", status);
        dnnl_primitive_desc_destroy(conv_pd);
        // oneDNN 3.x: 清理堆上分配的memory descriptors
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    // 从primitive descriptor查询实际使用的memory descriptors
    const_dnnl_memory_desc_t conv_src_md = NULL;
    const_dnnl_memory_desc_t conv_weights_md = NULL;
    const_dnnl_memory_desc_t conv_dst_md = NULL;
    
    status = dnnl_primitive_desc_query(conv_pd, dnnl_query_src_md, 0, &conv_src_md);
    if (status != dnnl_success || !conv_src_md) {
        fengwu_eprintf( "ERROR: Failed to query src memory desc from primitive desc: %d\n", status);
        dnnl_primitive_destroy(conv);
        dnnl_primitive_desc_destroy(conv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    status = dnnl_primitive_desc_query(conv_pd, dnnl_query_weights_md, 0, &conv_weights_md);
    if (status != dnnl_success || !conv_weights_md) {
        fengwu_eprintf( "ERROR: Failed to query weights memory desc from primitive desc: %d\n", status);
        dnnl_primitive_destroy(conv);
        dnnl_primitive_desc_destroy(conv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    status = dnnl_primitive_desc_query(conv_pd, dnnl_query_dst_md, 0, &conv_dst_md);
    if (status != dnnl_success || !conv_dst_md) {
        fengwu_eprintf( "ERROR: Failed to query dst memory desc from primitive desc: %d\n", status);
        dnnl_primitive_destroy(conv);
        dnnl_primitive_desc_destroy(conv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    // 创建内存对象 - 使用从primitive descriptor查询得到的memory descriptors
    dnnl_memory_t src_mem, weights_mem, bias_mem, dst_mem;
    status = dnnl_memory_create(&src_mem, conv_src_md, g_conv_engine, input->data);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create src memory: %d\n", status);
        dnnl_primitive_destroy(conv);
        dnnl_primitive_desc_destroy(conv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    status = dnnl_memory_create(&weights_mem, conv_weights_md, g_conv_engine, (void*)weight->data);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create weights memory: %d\n", status);
        dnnl_memory_destroy(src_mem);
        dnnl_primitive_destroy(conv);
        dnnl_primitive_desc_destroy(conv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    if (bias) {
        status = dnnl_memory_create(&bias_mem, bias_md, g_conv_engine, (void*)bias->data);
        if (status != dnnl_success) {
            fengwu_eprintf( "ERROR: Failed to create bias memory: %d\n", status);
            dnnl_memory_destroy(weights_mem);
            dnnl_memory_destroy(src_mem);
            dnnl_primitive_destroy(conv);
            dnnl_primitive_desc_destroy(conv_pd);
            dnnl_memory_desc_destroy(dst_md);
            dnnl_memory_desc_destroy(bias_md);
            dnnl_memory_desc_destroy(weights_md);
            dnnl_memory_desc_destroy(src_md);
            return;
        }
    }
    
    status = dnnl_memory_create(&dst_mem, conv_dst_md, g_conv_engine, output->data);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create dst memory: %d\n", status);
        if (bias) dnnl_memory_destroy(bias_mem);
        dnnl_memory_destroy(weights_mem);
        dnnl_memory_destroy(src_mem);
        dnnl_primitive_destroy(conv);
        dnnl_primitive_desc_destroy(conv_pd);
        // oneDNN 3.x: 清理堆上分配的memory descriptors
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    // 设置参数
    dnnl_exec_arg_t args[4];
    int num_args = 0;
    args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_SRC, src_mem};
    args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_WEIGHTS, weights_mem};
    if (bias) {
        args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_BIAS, bias_mem};
    }
    args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_DST, dst_mem};
    
    // 执行卷积
    status = dnnl_primitive_execute(conv, g_conv_stream, num_args, args);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to execute convolution: %d\n", status);
    }
    
    status = dnnl_stream_wait(g_conv_stream);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to wait for stream: %d\n", status);
    }
    
    // 清理资源
    dnnl_memory_destroy(dst_mem);
    if (bias) {
        dnnl_memory_destroy(bias_mem);
    }
    dnnl_memory_destroy(weights_mem);
    dnnl_memory_destroy(src_mem);
    dnnl_primitive_destroy(conv);
    dnnl_primitive_desc_destroy(conv_pd);
    
    // oneDNN 3.x: 清理堆上分配的memory descriptors
    dnnl_memory_desc_destroy(dst_md);
    if (bias) {
        dnnl_memory_desc_destroy(bias_md);
    }
    dnnl_memory_desc_destroy(weights_md);
    dnnl_memory_desc_destroy(src_md);
    TIMING_FUNC_END();
}

// 转置卷积实现
void op_conv_transpose2d(const Tensor* input, const Tensor* weight, const Tensor* bias,
                         Tensor* output, int32_t stride_h, int32_t stride_w,
                         int32_t pad_h, int32_t pad_w, OpContext* ctx) {
    // 初始化全局engine和stream
    if (init_conv_onednn() != 0) {
        fengwu_eprintf( "ERROR: Failed to initialize oneDNN for conv_transpose\n");
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    dnnl_status_t status;
    
    // 定义内存描述符 - oneDNN 3.x使用堆上分配的指针
    dnnl_memory_desc_t src_md = NULL;
    dnnl_memory_desc_t weights_md = NULL;
    dnnl_memory_desc_t bias_md = NULL;
    dnnl_memory_desc_t dst_md = NULL;
    
    dnnl_dims_t src_dims = {input->shape[0], input->shape[1], input->shape[2], input->shape[3]};
    // PyTorch ConvTranspose2d权重内存布局: [in_ch, out_ch, kH, kW] (即 iohw)
    // oneDNN deconv权重dims约定: {OC=out_ch, IC=in_ch, kH, kW}
    // 使用 dnnl_iohw 格式标签告知oneDNN实际内存是 [IC, OC, kH, kW]，
    // 这样dims可以按oneDNN约定写成 {OC, IC, kH, kW}，而数据指针无需转置。
    dnnl_dims_t weights_dims = {weight->shape[1], weight->shape[0], weight->shape[2], weight->shape[3]};
    dnnl_dims_t bias_dims = {weight->shape[1]};  // 输出通道数 = dst_ch = weight->shape[1]
    dnnl_dims_t dst_dims = {output->shape[0], output->shape[1], output->shape[2], output->shape[3]};
    
    status = dnnl_memory_desc_create_with_tag(&src_md, 4, src_dims, dnnl_f32, dnnl_nchw);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create src memory desc: %d\n", status);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    // dnnl_iohw: 内存布局为 [IC, OC, kH, kW]，与PyTorch ConvTranspose2d权重一致
    status = dnnl_memory_desc_create_with_tag(&weights_md, 4, weights_dims, dnnl_f32, dnnl_iohw);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create weights memory desc: %d\n", status);
        memset(output->data, 0, output->size * sizeof(float));
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    if (bias) {
        status = dnnl_memory_desc_create_with_tag(&bias_md, 1, bias_dims, dnnl_f32, dnnl_x);
        if (status != dnnl_success) {
            fengwu_eprintf( "ERROR: Failed to create bias memory desc: %d\n", status);
            memset(output->data, 0, output->size * sizeof(float));
            dnnl_memory_desc_destroy(weights_md);
            dnnl_memory_desc_destroy(src_md);
            return;
        }
    }
    
    status = dnnl_memory_desc_create_with_tag(&dst_md, 4, dst_dims, dnnl_f32, dnnl_nchw);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create dst memory desc: %d\n", status);
        memset(output->data, 0, output->size * sizeof(float));
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    // 创建反卷积原语描述符
    dnnl_dims_t strides = {stride_h, stride_w};
    dnnl_dims_t padding = {pad_h, pad_w};
    dnnl_dims_t dilation = {0, 0};

    // // 调试：打印所有实际传入的维度
    // fengwu_eprintf( "DEBUG deconv: src[%lld,%lld,%lld,%lld] weight_raw[%lld,%lld,%lld,%lld] "
    //         "weights_dims[%lld,%lld,%lld,%lld] dst[%lld,%lld,%lld,%lld] stride[%d,%d] pad[%d,%d]\n",
    //         (long long)src_dims[0], (long long)src_dims[1], (long long)src_dims[2], (long long)src_dims[3],
    //         (long long)weight->shape[0], (long long)weight->shape[1], (long long)weight->shape[2], (long long)weight->shape[3],
    //         (long long)weights_dims[0], (long long)weights_dims[1], (long long)weights_dims[2], (long long)weights_dims[3],
    //         (long long)dst_dims[0], (long long)dst_dims[1], (long long)dst_dims[2], (long long)dst_dims[3],
    //         stride_h, stride_w, pad_h, pad_w);
    // // 验证：oneDNN deconv输出尺寸公式 H_out = (H_in-1)*stride - 2*pad + dilation*(kH-1) + 1 + output_padding
    // // dilation=0在oneDNN中表示实际dilation=1，所以: H_out = (H_in-1)*stride - 2*pad + kH
    // fengwu_eprintf( "DEBUG deconv: expected dst H=%lld W=%lld (formula: (src_H-1)*stride+kH-2*pad)\n",
    //         (long long)((src_dims[2]-1)*stride_h - 2*pad_h + weights_dims[2]),
    //         (long long)((src_dims[3]-1)*stride_w - 2*pad_w + weights_dims[3]));
    // fflush(stderr);

    dnnl_primitive_desc_t deconv_pd;
    status = dnnl_deconvolution_forward_primitive_desc_create(&deconv_pd, g_conv_engine, dnnl_forward_inference,
                                                      dnnl_deconvolution_direct,
                                                      src_md, weights_md, bias ? bias_md : NULL, dst_md,
                                                      strides, dilation, padding, padding, NULL);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create deconvolution primitive desc: %d\n", status);
        memset(output->data, 0, output->size * sizeof(float));
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    // 创建原语
    dnnl_primitive_t deconv;
    status = dnnl_primitive_create(&deconv, deconv_pd);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create deconvolution primitive: %d\n", status);
        dnnl_primitive_desc_destroy(deconv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    // 从primitive descriptor查询实际使用的memory descriptors
    const_dnnl_memory_desc_t deconv_src_md = NULL;
    const_dnnl_memory_desc_t deconv_weights_md = NULL;
    const_dnnl_memory_desc_t deconv_dst_md = NULL;
    
    status = dnnl_primitive_desc_query(deconv_pd, dnnl_query_src_md, 0, &deconv_src_md);
    if (status != dnnl_success || !deconv_src_md) {
        fengwu_eprintf( "ERROR: Failed to query src memory desc from primitive desc: %d\n", status);
        dnnl_primitive_destroy(deconv);
        dnnl_primitive_desc_destroy(deconv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    status = dnnl_primitive_desc_query(deconv_pd, dnnl_query_weights_md, 0, &deconv_weights_md);
    if (status != dnnl_success || !deconv_weights_md) {
        fengwu_eprintf( "ERROR: Failed to query weights memory desc from primitive desc: %d\n", status);
        dnnl_primitive_destroy(deconv);
        dnnl_primitive_desc_destroy(deconv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    status = dnnl_primitive_desc_query(deconv_pd, dnnl_query_dst_md, 0, &deconv_dst_md);
    if (status != dnnl_success || !deconv_dst_md) {
        fengwu_eprintf( "ERROR: Failed to query dst memory desc from primitive desc: %d\n", status);
        dnnl_primitive_destroy(deconv);
        dnnl_primitive_desc_destroy(deconv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    // 创建内存对象 - 使用从primitive descriptor查询得到的memory descriptors
    dnnl_memory_t src_mem, weights_mem, bias_mem, dst_mem;
    status = dnnl_memory_create(&src_mem, deconv_src_md, g_conv_engine, input->data);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create src memory: %d\n", status);
        dnnl_primitive_destroy(deconv);
        dnnl_primitive_desc_destroy(deconv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    status = dnnl_memory_create(&weights_mem, deconv_weights_md, g_conv_engine, (void*)weight->data);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create weights memory: %d\n", status);
        dnnl_memory_destroy(src_mem);
        dnnl_primitive_destroy(deconv);
        dnnl_primitive_desc_destroy(deconv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    if (bias) {
        status = dnnl_memory_create(&bias_mem, bias_md, g_conv_engine, (void*)bias->data);
        if (status != dnnl_success) {
            fengwu_eprintf( "ERROR: Failed to create bias memory: %d\n", status);
            dnnl_memory_destroy(weights_mem);
            dnnl_memory_destroy(src_mem);
            dnnl_primitive_destroy(deconv);
            dnnl_primitive_desc_destroy(deconv_pd);
            dnnl_memory_desc_destroy(dst_md);
            dnnl_memory_desc_destroy(bias_md);
            dnnl_memory_desc_destroy(weights_md);
            dnnl_memory_desc_destroy(src_md);
            return;
        }
    }
    
    status = dnnl_memory_create(&dst_mem, deconv_dst_md, g_conv_engine, output->data);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to create dst memory: %d\n", status);
        if (bias) dnnl_memory_destroy(bias_mem);
        dnnl_memory_destroy(weights_mem);
        dnnl_memory_destroy(src_mem);
        dnnl_primitive_destroy(deconv);
        dnnl_primitive_desc_destroy(deconv_pd);
        dnnl_memory_desc_destroy(dst_md);
        if (bias) dnnl_memory_desc_destroy(bias_md);
        dnnl_memory_desc_destroy(weights_md);
        dnnl_memory_desc_destroy(src_md);
        return;
    }
    
    // 设置参数
    dnnl_exec_arg_t args[4];
    int num_args = 0;
    args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_SRC, src_mem};
    args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_WEIGHTS, weights_mem};
    if (bias) {
        args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_BIAS, bias_mem};
    }
    args[num_args++] = (dnnl_exec_arg_t){DNNL_ARG_DST, dst_mem};
    
    // 执行反卷积
    status = dnnl_primitive_execute(deconv, g_conv_stream, num_args, args);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to execute deconvolution: %d\n", status);
    }
    
    status = dnnl_stream_wait(g_conv_stream);
    if (status != dnnl_success) {
        fengwu_eprintf( "ERROR: Failed to wait for stream: %d\n", status);
    }
    
    // 清理资源
    dnnl_memory_destroy(dst_mem);
    if (bias) {
        dnnl_memory_destroy(bias_mem);
    }
    dnnl_memory_destroy(weights_mem);
    dnnl_memory_destroy(src_mem);
    dnnl_primitive_destroy(deconv);
    dnnl_primitive_desc_destroy(deconv_pd);
    
    // oneDNN 3.x: 清理堆上分配的memory descriptors
    dnnl_memory_desc_destroy(dst_md);
    if (bias) {
        dnnl_memory_desc_destroy(bias_md);
    }
    dnnl_memory_desc_destroy(weights_md);
    dnnl_memory_desc_destroy(src_md);
}

#elif defined(USE_SWDNN)
// ===================== SW平台：swdnn实现 =====================
#pragma message("[conv] backend: swdnn")
#include "../../c_model/include/swdnn.h"
#include <stdint.h>
#include <assert.h>
#include <math.h>
#include <omp.h>
#include <stdlib.h>
#include <stdio.h>

/* ========== 与 c_model/layers.h 一致的卷积参数与常量 ========== */
#define CONV_DILATION  1
#define CONV_GROUP     1

typedef struct ConvParaStruct {
    int N;
    int Ci;
    int Hi;
    int Wi;
    int Co;
    int Ho;
    int Wo;
    int group;
    int Kh;
    int Kw;
} ConvPara;
typedef struct ConvParaStruct *ConvPara_t;

/* 与 c_model layers.h 中 comp_outshape 一致 */
static void comp_outshape(int Hi, int Wi, int Khw, int Pad, int Stride, int *Ho, int *Wo) {
    *Ho = (Hi + Pad * 2 - CONV_DILATION * (Khw - 1) - 1) / Stride + 1;
    *Wo = (Wi + Pad * 2 - CONV_DILATION * (Khw - 1) - 1) / Stride + 1;
}

/* get_blocks 由 swdnn 库提供，用于 GEMM 分块 */
extern void get_blocks(int M, int N, int K, int *bM, int *bN, int *bK, int *kernel_type);

/*
 * 与 c_model/model/layers.c 中 get_conv_block_size 完全一致的实现。
 * 根据 ConvPara 计算 im2col 与 gemm 所需缓冲区大小，并设置指针。
 * 要求 ptr_malloc_size >= col_buffer_size + gemm_buffer_size。
 */
static void get_conv_block_size(const ConvPara_t p, const float *ptr, int64_t ptr_malloc_size,
                                int64_t *im2col_malloc_size, int64_t *gemm_malloc_size,
                                float **gemm_malloc_ptr, float **im2col_malloc_ptr) {
    int64_t col_buffer_size = (int64_t)(p->Ci / p->group) * 1 * p->Kh * p->Kw * p->Ho * p->Wo;
    int gemm_M = p->Co;
    int gemm_N = p->Ho * p->Wo;
    int gemm_K = (p->Ci / p->group) * 1 * p->Kh * p->Kw;
    int bM, bN, bK, kernel_type;
    get_blocks(gemm_M, gemm_N, gemm_K, &bM, &bN, &bK, &kernel_type);
    int Mend = ((gemm_M + bM - 1) / bM) * bM;
    int Nend = ((gemm_N + bN - 1) / bN) * bN;
    int Kend = ((gemm_K + bK - 1) / bK) * bK;
    int64_t gemm_buffer_size = 0;
    if (Mend > gemm_M || Kend > gemm_K) gemm_buffer_size += (int64_t)Mend * Kend;
    if (Nend > gemm_N || Kend > gemm_K) gemm_buffer_size += (int64_t)Nend * Kend;
    if (Mend > gemm_M || Nend > gemm_N) gemm_buffer_size += (int64_t)Mend * Nend;

    *im2col_malloc_size = col_buffer_size;
    *gemm_malloc_size = gemm_buffer_size;
    assert(ptr_malloc_size >= (col_buffer_size + gemm_buffer_size));
    *im2col_malloc_ptr = (float *)ptr;
    *gemm_malloc_ptr = (float *)ptr + col_buffer_size;
}

/*
 * 仅计算卷积所需 workspace 总大小（元素个数），用于先分配再调用 get_conv_block_size。
 * 与 get_conv_block_size 内部公式一致。
 */
static void get_conv_workspace_size(const ConvPara_t p, int64_t *im2col_size, int64_t *gemm_size) {
    int64_t col_buffer_size = (int64_t)(p->Ci / p->group) * 1 * p->Kh * p->Kw * p->Ho * p->Wo;
    int gemm_M = p->Co;
    int gemm_N = p->Ho * p->Wo;
    int gemm_K = (p->Ci / p->group) * 1 * p->Kh * p->Kw;
    int bM, bN, bK, kernel_type;
    get_blocks(gemm_M, gemm_N, gemm_K, &bM, &bN, &bK, &kernel_type);
    int Mend = ((gemm_M + bM - 1) / bM) * bM;
    int Nend = ((gemm_N + bN - 1) / bN) * bN;
    int Kend = ((gemm_K + bK - 1) / bK) * bK;
    int64_t gemm_buffer_size = 0;
    if (Mend > gemm_M || Kend > gemm_K) gemm_buffer_size += (int64_t)Mend * Kend;
    if (Nend > gemm_N || Kend > gemm_K) gemm_buffer_size += (int64_t)Nend * Kend;
    if (Mend > gemm_M || Nend > gemm_N) gemm_buffer_size += (int64_t)Mend * Nend;

    *im2col_size = col_buffer_size;
    *gemm_size = gemm_buffer_size;
}

/*
 * 反卷积（deconv/col2im）workspace 大小计算。
 * swdnn deconv 内部的 col_buffer_size = Co * Kh * Kw * Hi * Wi
 * 即以输出通道×核×输入空间为基准，与正卷积方向相反。
 * gemm 维度同理：M=Ci, N=Hi*Wi, K=Co*Kh*Kw
 */
static void get_deconv_workspace_size(const ConvPara_t p, int64_t *im2col_size, int64_t *gemm_size) {
    /* col2im buffer: Co * Kh * Kw * Hi * Wi */
    int64_t col_buffer_size = (int64_t)(p->Co / p->group) * p->Kh * p->Kw * p->Hi * p->Wi;
    int gemm_M = p->Ci;
    int gemm_N = p->Hi * p->Wi;
    int gemm_K = (p->Co / p->group) * p->Kh * p->Kw;
    int bM, bN, bK, kernel_type;
    get_blocks(gemm_M, gemm_N, gemm_K, &bM, &bN, &bK, &kernel_type);
    int Mend = ((gemm_M + bM - 1) / bM) * bM;
    int Nend = ((gemm_N + bN - 1) / bN) * bN;
    int Kend = ((gemm_K + bK - 1) / bK) * bK;
    int64_t gemm_buffer_size = 0;
    if (Mend > gemm_M || Kend > gemm_K) gemm_buffer_size += (int64_t)Mend * Kend;
    if (Nend > gemm_N || Kend > gemm_K) gemm_buffer_size += (int64_t)Nend * Kend;
    if (Mend > gemm_M || Nend > gemm_N) gemm_buffer_size += (int64_t)Mend * Nend;

    *im2col_size = col_buffer_size;
    *gemm_size = gemm_buffer_size;
}

/* ========== 全局 SWDNN 描述符（与 c_model 单 handle/多 descriptor 用法对应） ========== */
static swdnnHandle_t g_conv_handle = NULL;
static swdnnTensorDescriptor_t g_xDesc = NULL;
static swdnnTensorDescriptor_t g_yDesc = NULL;
static swdnnTensorDescriptor_t g_bDesc = NULL;
static swdnnFilterDescriptor_t g_wDesc = NULL;
static swdnnConvolutionDescriptor_t g_convDesc = NULL;
static swdnnDeconvolutionDescriptor_t g_deconvDesc = NULL;
static int g_conv_swdnn_initialized = 0;
static omp_lock_t g_init_lock;

static void init_lock_once(void) {
    static int lock_initialized = 0;
#pragma omp critical
    {
        if (!lock_initialized) {
            omp_init_lock(&g_init_lock);
            lock_initialized = 1;
        }
    }
}

static int init_conv_swdnn(void) {
    int init_result = 0;
    swdnnStatus_t status;

    if (g_conv_swdnn_initialized)
        return 0;

    init_lock_once();
    omp_set_lock(&g_init_lock);
    if (g_conv_swdnn_initialized) {
        omp_unset_lock(&g_init_lock);
        return 0;
    }

    status = swdnnCreate(&g_conv_handle);
    if (status != SWDNN_STATUS_SUCCESS) {
#pragma omp master
        { fengwu_eprintf( "ERROR: swdnnCreate failed: %d\n", status); }
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateTensorDescriptor(&g_xDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroy(g_conv_handle);
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateTensorDescriptor(&g_yDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroyTensorDescriptor(g_xDesc);
        swdnnDestroy(g_conv_handle);
        g_xDesc = NULL;
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateTensorDescriptor(&g_bDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroyTensorDescriptor(g_yDesc);
        swdnnDestroyTensorDescriptor(g_xDesc);
        swdnnDestroy(g_conv_handle);
        g_yDesc = g_xDesc = NULL;
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateFilterDescriptor(&g_wDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroyTensorDescriptor(g_bDesc);
        swdnnDestroyTensorDescriptor(g_yDesc);
        swdnnDestroyTensorDescriptor(g_xDesc);
        swdnnDestroy(g_conv_handle);
        g_bDesc = g_yDesc = g_xDesc = NULL;
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateConvolutionDescriptor(&g_convDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroyFilterDescriptor(g_wDesc);
        swdnnDestroyTensorDescriptor(g_bDesc);
        swdnnDestroyTensorDescriptor(g_yDesc);
        swdnnDestroyTensorDescriptor(g_xDesc);
        swdnnDestroy(g_conv_handle);
        g_wDesc = g_bDesc = g_yDesc = g_xDesc = NULL;
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    status = swdnnCreateDeconvolutionDescriptor(&g_deconvDesc);
    if (status != SWDNN_STATUS_SUCCESS) {
        swdnnDestroyConvolutionDescriptor(g_convDesc);
        swdnnDestroyFilterDescriptor(g_wDesc);
        swdnnDestroyTensorDescriptor(g_bDesc);
        swdnnDestroyTensorDescriptor(g_yDesc);
        swdnnDestroyTensorDescriptor(g_xDesc);
        swdnnDestroy(g_conv_handle);
        g_convDesc = g_wDesc = g_bDesc = g_yDesc = g_xDesc = NULL;
        g_conv_handle = NULL;
        init_result = -1;
        goto unlock;
    }

    g_conv_swdnn_initialized = 1;
unlock:
    omp_unset_lock(&g_init_lock);
    return init_result;
}

void cleanup_conv_swdnn(void) {
    if (g_deconvDesc != NULL) {
        swdnnDestroyDeconvolutionDescriptor(g_deconvDesc);
        g_deconvDesc = NULL;
    }
    if (g_convDesc != NULL) {
        swdnnDestroyConvolutionDescriptor(g_convDesc);
        g_convDesc = NULL;
    }
    if (g_wDesc != NULL) {
        swdnnDestroyFilterDescriptor(g_wDesc);
        g_wDesc = NULL;
    }
    if (g_bDesc != NULL) {
        swdnnDestroyTensorDescriptor(g_bDesc);
        g_bDesc = NULL;
    }
    if (g_yDesc != NULL) {
        swdnnDestroyTensorDescriptor(g_yDesc);
        g_yDesc = NULL;
    }
    if (g_xDesc != NULL) {
        swdnnDestroyTensorDescriptor(g_xDesc);
        g_xDesc = NULL;
    }
    if (g_conv_handle != NULL) {
        swdnnDestroy(g_conv_handle);
        g_conv_handle = NULL;
    }
    g_conv_swdnn_initialized = 0;
}

/* ========== op_conv2d：与 c_model conv2d 对齐 ========== */
void op_conv2d(const Tensor *input, const Tensor *weight, const Tensor *bias,
               Tensor *output, int32_t stride_h, int32_t stride_w,
               int32_t pad_h, int32_t pad_w, OpContext *ctx) {
    TIMING_FUNC_START();
    
    // 关键修复：确保 swdnn 库能够充分利用从核加速
    // swdnn 库内部使用 OpenMP 进行并行化，需要设置正确的线程数
    // 优先使用环境变量 OMP_NUM_THREADS（bsub 可能会设置）
    // 如果没有设置环境变量，使用 ctx->num_threads（如果有效）
    // 否则使用默认值 64（对应 -cgsp 64 的从核数量）
    const char* omp_num_threads_env = getenv("OMP_NUM_THREADS");
    int target_threads = 64;  // 默认使用 64 个从核
    if (omp_num_threads_env != NULL) {
        int env_threads = atoi(omp_num_threads_env);
        if (env_threads > 0) {
            target_threads = env_threads;
        }
    } else if (ctx && ctx->num_threads > 0) {
        target_threads = ctx->num_threads;
    }
    // 设置 OpenMP 线程数，确保 swdnn 库能够充分利用从核
    omp_set_num_threads(target_threads);

    if (init_conv_swdnn() != 0) {
        fengwu_eprintf( "ERROR: init_conv_swdnn failed\n");
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }

    /* 与 layers.c 一致：NCHW, Stride, Dilation, 输出尺寸 */
    int N = (int)input->shape[0];
    int Ci = (int)input->shape[1];
    int Hi = (int)input->shape[2];
    int Wi = (int)input->shape[3];
    int Co = (int)weight->shape[0];
    int Kh = (int)weight->shape[2];
    int Kw = (int)weight->shape[3];
    int Ho = (Hi + pad_h * 2 - CONV_DILATION * (Kh - 1) - 1) / stride_h + 1;
    int Wo = (Wi + pad_w * 2 - CONV_DILATION * (Kw - 1) - 1) / stride_w + 1;

    ConvPara p;
    p.N = N;
    p.Ci = Ci;
    p.Hi = Hi;
    p.Wi = Wi;
    p.Co = Co;
    p.Ho = Ho;
    p.Wo = Wo;
    p.group = CONV_GROUP;
    p.Kh = Kh;
    p.Kw = Kw;

    /* 先算 workspace 大小再分配，与 c_model 的 buffer_ptr/buffer_size 用法一致 */
    int64_t col_size, gemm_size;
    get_conv_workspace_size(&p, &col_size, &gemm_size);
    int64_t total_elems = col_size + gemm_size;
    float *buffer_ptr = (float *)fengwu_malloc((size_t)total_elems * sizeof(float));
    if (!buffer_ptr) {
        fengwu_eprintf( "ERROR: conv workspace malloc failed: %lld elements\n", (long long)total_elems);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }

    int64_t im2col_malloc_size, gemm_malloc_size;
    float *im2col_malloc_ptr, *gemm_malloc_ptr;
    get_conv_block_size(&p, buffer_ptr, total_elems,
                        &im2col_malloc_size, &gemm_malloc_size,
                        &gemm_malloc_ptr, &im2col_malloc_ptr);

    /* 与 layers.c 一致的描述符：format, dataType, Group */
    swdnnTensorFormat_t format = SWDNN_TENSOR_NCHW;
    swdnnDataType_t dataType = SWDNN_DATA_FLOAT;
    float alpha = 1.0f;
    float beta = 0.0f;
    swdnnStatus_t status;

    status = swdnnSetTensor4dDescriptor(g_xDesc, format, dataType, N, Ci, Hi, Wi);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    /* 与 layers.c：wDesc 为 Co, Ci/Group, Khw, Khw，注意参数顺序是 (filterDesc, format, dataType, ...) */
    status = swdnnSetFilter4dDescriptor(g_wDesc, format, dataType, Co, Ci / CONV_GROUP, Kh, Kw);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetTensor4dDescriptor(g_bDesc, format, dataType, 1, Co, 1, 1);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetTensor4dDescriptor(g_yDesc, format, dataType, N, Co, Ho, Wo);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    /* 与 layers.c：Pad, Pad, Stride, Stride, Dilation, Dilation, mode, dataType */
    status = swdnnSetConvolution2dDescriptor(g_convDesc, pad_h, pad_w, stride_h, stride_w,
                                           CONV_DILATION, CONV_DILATION, SWDNN_CONVOLUTION, dataType);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetConvolutionGroupCount(g_convDesc, CONV_GROUP);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    
    if (bias) {
        status = swdnnConvolutionBiasForward_malloc(g_conv_handle, &alpha, g_xDesc, input->data,
                                                   g_wDesc, weight->data, g_bDesc, bias->data,
                                                   g_convDesc, SWDNN_CONVOLUTION_FWD_ALGO_IM2COL,
                                                   &beta, g_yDesc, output->data,
                                                   im2col_malloc_ptr, im2col_malloc_size,
                                                   gemm_malloc_ptr, gemm_malloc_size);
    } else {
        status = swdnnConvolutionForward_malloc(g_conv_handle, &alpha, g_xDesc, input->data,
                                               g_wDesc, weight->data, g_convDesc,
                                               SWDNN_CONVOLUTION_FWD_ALGO_IM2COL,
                                               &beta, g_yDesc, output->data,
                                               im2col_malloc_ptr, im2col_malloc_size,
                                               gemm_malloc_ptr, gemm_malloc_size);
    }

    fengwu_free(buffer_ptr);
    
    if (status != SWDNN_STATUS_SUCCESS) {
        memset(output->data, 0, output->size * sizeof(float));
    }
    TIMING_FUNC_END();
}

/*
 * 反卷积 workspace 分块设置，与 get_conv_block_size 对应但使用 deconv 的 col buffer 公式。
 * col_buffer_size = Co * Kh * Kw * Hi * Wi
 */
static void get_deconv_block_size(const ConvPara_t p, const float *ptr, int64_t ptr_malloc_size,
                                  int64_t *im2col_malloc_size, int64_t *gemm_malloc_size,
                                  float **gemm_malloc_ptr, float **im2col_malloc_ptr) {
    int64_t col_buffer_size = (int64_t)(p->Co / p->group) * p->Kh * p->Kw * p->Hi * p->Wi;
    int gemm_M = p->Ci;
    int gemm_N = p->Hi * p->Wi;
    int gemm_K = (p->Co / p->group) * p->Kh * p->Kw;
    int bM, bN, bK, kernel_type;
    get_blocks(gemm_M, gemm_N, gemm_K, &bM, &bN, &bK, &kernel_type);
    int Mend = ((gemm_M + bM - 1) / bM) * bM;
    int Nend = ((gemm_N + bN - 1) / bN) * bN;
    int Kend = ((gemm_K + bK - 1) / bK) * bK;
    int64_t gemm_buffer_size = 0;
    if (Mend > gemm_M || Kend > gemm_K) gemm_buffer_size += (int64_t)Mend * Kend;
    if (Nend > gemm_N || Kend > gemm_K) gemm_buffer_size += (int64_t)Nend * Kend;
    if (Mend > gemm_M || Nend > gemm_N) gemm_buffer_size += (int64_t)Mend * Nend;

    *im2col_malloc_size = col_buffer_size;
    *gemm_malloc_size = gemm_buffer_size;
    assert(ptr_malloc_size >= (col_buffer_size + gemm_buffer_size));
    *im2col_malloc_ptr = (float *)ptr;
    *gemm_malloc_ptr = (float *)ptr + col_buffer_size;
}

/* ========== op_conv_transpose2d ========== */
void op_conv_transpose2d(const Tensor *input, const Tensor *weight, const Tensor *bias,
                         Tensor *output, int32_t stride_h, int32_t stride_w,
                         int32_t pad_h, int32_t pad_w, OpContext *ctx) {
    // 关键修复：确保 swdnn 库能够充分利用从核加速
    // 设置 OpenMP 线程数以充分利用从核
    const char* omp_num_threads_env = getenv("OMP_NUM_THREADS");
    int target_threads = 64;  // 默认使用 64 个从核
    if (omp_num_threads_env != NULL) {
        int env_threads = atoi(omp_num_threads_env);
        if (env_threads > 0) {
            target_threads = env_threads;
        }
    } else if (ctx && ctx->num_threads > 0) {
        target_threads = ctx->num_threads;
    }
    omp_set_num_threads(target_threads);

    if (init_conv_swdnn() != 0) {
        fengwu_eprintf( "ERROR: init_conv_swdnn failed (deconv)\n");
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }

    int N = (int)input->shape[0];
    int Ci = (int)input->shape[1];
    int Hi = (int)input->shape[2];
    int Wi = (int)input->shape[3];
    int Co = (int)weight->shape[1]; /* 反卷积输出通道 */
    int Kh = (int)weight->shape[2];
    int Kw = (int)weight->shape[3];
    int Ho = (int)output->shape[2];
    int Wo = (int)output->shape[3];

    ConvPara p;
    p.N = N;
    p.Ci = Ci;
    p.Hi = Hi;
    p.Wi = Wi;
    p.Co = Co;
    p.Ho = Ho;
    p.Wo = Wo;
    p.group = CONV_GROUP;
    p.Kh = Kh;
    p.Kw = Kw;

    int64_t col_size, gemm_size;
    get_deconv_workspace_size(&p, &col_size, &gemm_size);
    int64_t total_elems = col_size + gemm_size;
    float *buffer_ptr = (float *)fengwu_malloc((size_t)total_elems * sizeof(float));
    if (!buffer_ptr) {
        fengwu_eprintf( "ERROR: deconv workspace malloc failed\n");
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }

    int64_t im2col_malloc_size, gemm_malloc_size;
    float *im2col_malloc_ptr, *gemm_malloc_ptr;
    get_deconv_block_size(&p, buffer_ptr, total_elems,
                        &im2col_malloc_size, &gemm_malloc_size,
                        &gemm_malloc_ptr, &im2col_malloc_ptr);

    swdnnTensorFormat_t format = SWDNN_TENSOR_NCHW;
    swdnnDataType_t dataType = SWDNN_DATA_FLOAT;
    float alpha = 1.0f;
    float beta = 0.0f;
    swdnnStatus_t status;

    status = swdnnSetTensor4dDescriptor(g_xDesc, format, dataType, N, Ci, Hi, Wi);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetFilter4dDescriptor(g_wDesc, format, dataType, (int)weight->shape[0], Co, Kh, Kw);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetTensor4dDescriptor(g_bDesc, format, dataType, 1, Co, 1, 1);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetTensor4dDescriptor(g_yDesc, format, dataType, N, Co, Ho, Wo);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }
    status = swdnnSetDeconvolution2dDescriptor(g_deconvDesc, pad_h, pad_w, stride_h, stride_w, 0, 0, CONV_DILATION, CONV_DILATION, SWDNN_CONVOLUTION, dataType);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_free(buffer_ptr);
        memset(output->data, 0, output->size * sizeof(float));
        return;
    }

    if (bias) {
        status = swdnnDeconvolutionBiasForward_malloc(g_conv_handle, &alpha, g_xDesc, input->data,
                                                      g_wDesc, weight->data, g_bDesc, bias->data,
                                                      g_deconvDesc, SWDNN_CONVOLUTION_FWD_ALGO_IM2COL,
                                                      &beta, g_yDesc, output->data,
                                                      im2col_malloc_ptr, im2col_malloc_size,
                                                      gemm_malloc_ptr, gemm_malloc_size);
    } else {
        status = swdnnDeconvolutionForward_malloc(g_conv_handle, &alpha, g_xDesc, input->data,
                                                  g_wDesc, weight->data, g_deconvDesc,
                                                  SWDNN_CONVOLUTION_FWD_ALGO_IM2COL,
                                                  &beta, g_yDesc, output->data,
                                                  im2col_malloc_ptr, im2col_malloc_size,
                                                  gemm_malloc_ptr, gemm_malloc_size);
    }

    fengwu_free(buffer_ptr);
    if (status != SWDNN_STATUS_SUCCESS) {
        fengwu_eprintf( "ERROR: swdnn deconv forward failed: %d\n", status);
    }
}

#elif defined(ARCH_920F) || defined(ARCH_X86)
// ===================== 920F/X86平台：im2col + sgemm_ 实现（无 oneDNN） =====================
#pragma message("[conv] backend: im2col + sgemm (no oneDNN)")
#include <omp.h>
#include <math.h>

extern void sgemm_(const char* transa, const char* transb,
                   const int* m, const int* n, const int* k,
                   const float* alpha, const float* a, const int* lda,
                   const float* b, const int* ldb,
                   const float* beta, float* c, const int* ldc);

void cleanup_conv_onednn(void) { (void)0; }
void op_onednn_warmup_conv(void) { (void)0; }

static void im2col(const float* data_im, int C, int H, int W,
                   int KH, int KW, int pad_h, int pad_w,
                   int stride_h, int stride_w,
                   int OH, int OW, float* data_col) {
    int channels_col = C * KH * KW;
    #pragma omp parallel for
    for (int c = 0; c < channels_col; c++) {
        int w_offset = c % KW;
        int h_offset = (c / KW) % KH;
        int c_im = c / KH / KW;
        for (int h = 0; h < OH; h++) {
            int h_pad = h * stride_h - pad_h + h_offset;
            for (int w = 0; w < OW; w++) {
                int w_pad = w * stride_w - pad_w + w_offset;
                if (h_pad >= 0 && h_pad < H && w_pad >= 0 && w_pad < W)
                    data_col[(c * OH + h) * OW + w] = data_im[(c_im * H + h_pad) * W + w_pad];
                else
                    data_col[(c * OH + h) * OW + w] = 0.0f;
            }
        }
    }
}

void op_conv2d(const Tensor* input, const Tensor* weight, const Tensor* bias,
               Tensor* output, int32_t stride_h, int32_t stride_w,
               int32_t pad_h, int32_t pad_w, OpContext* ctx) {
    TIMING_FUNC_START();
    int N  = (int)input->shape[0];
    int Ci = (int)input->shape[1];
    int Hi = (int)input->shape[2];
    int Wi = (int)input->shape[3];
    int Co = (int)weight->shape[0];
    int KH = (int)weight->shape[2];
    int KW = (int)weight->shape[3];
    int OH = (int)output->shape[2];
    int OW = (int)output->shape[3];

    int col_h = Ci * KH * KW;
    int col_w = OH * OW;
    float* col_buf = (float*)malloc((size_t)col_h * col_w * sizeof(float));
    if (!col_buf) {
        fengwu_eprintf("ERROR: conv2d im2col buffer alloc failed\n");
        memset(output->data, 0, output->size * sizeof(float));
        TIMING_FUNC_END();
        return;
    }

    const float* W_data = (const float*)weight->data;
    float* out_data = (float*)output->data;

    for (int n = 0; n < N; n++) {
        const float* in_n = (const float*)input->data + (int64_t)n * Ci * Hi * Wi;
        float* out_n = out_data + (int64_t)n * Co * OH * OW;

        im2col(in_n, Ci, Hi, Wi, KH, KW, pad_h, pad_w, stride_h, stride_w, OH, OW, col_buf);

        char tr_n = 'N';
        int m_blas = col_w, n_blas = Co, k_blas = col_h;
        float alpha = 1.0f, beta_v = 0.0f;
        sgemm_(&tr_n, &tr_n, &m_blas, &n_blas, &k_blas,
               &alpha, col_buf, &m_blas, W_data, &k_blas,
               &beta_v, out_n, &m_blas);

        if (bias) {
            const float* b_data = (const float*)bias->data;
            #pragma omp parallel for num_threads(ctx->num_threads)
            for (int c = 0; c < Co; c++) {
                float bv = b_data[c];
                float* row = out_n + (int64_t)c * OH * OW;
                for (int i = 0; i < OH * OW; i++)
                    row[i] += bv;
            }
        }
    }
    free(col_buf);
    TIMING_FUNC_END();
}

static void col2im(const float* data_col, int C, int H, int W,
                   int KH, int KW, int pad_h, int pad_w,
                   int stride_h, int stride_w,
                   int IH, int IW, float* data_im) {
    memset(data_im, 0, (size_t)C * IH * IW * sizeof(float));
    int channels_col = C * KH * KW;
    for (int c = 0; c < channels_col; c++) {
        int w_offset = c % KW;
        int h_offset = (c / KW) % KH;
        int c_im = c / KH / KW;
        for (int h = 0; h < H; h++) {
            int h_pad = h * stride_h - pad_h + h_offset;
            for (int w = 0; w < W; w++) {
                int w_pad = w * stride_w - pad_w + w_offset;
                if (h_pad >= 0 && h_pad < IH && w_pad >= 0 && w_pad < IW)
                    data_im[(c_im * IH + h_pad) * IW + w_pad] += data_col[(c * H + h) * W + w];
            }
        }
    }
}

void op_conv_transpose2d(const Tensor* input, const Tensor* weight, const Tensor* bias,
                         Tensor* output, int32_t stride_h, int32_t stride_w,
                         int32_t pad_h, int32_t pad_w, OpContext* ctx) {
    TIMING_FUNC_START();
    int N   = (int)input->shape[0];
    int Ci  = (int)input->shape[1];
    int Hi  = (int)input->shape[2];
    int Wi  = (int)input->shape[3];
    int Co  = (int)weight->shape[1];
    int KH  = (int)weight->shape[2];
    int KW  = (int)weight->shape[3];
    int OH  = (int)output->shape[2];
    int OW  = (int)output->shape[3];

    int col_h = Co * KH * KW;
    int col_w = Hi * Wi;
    float* col_buf = (float*)malloc((size_t)col_h * col_w * sizeof(float));
    if (!col_buf) {
        fengwu_eprintf("ERROR: conv_transpose2d col buffer alloc failed\n");
        memset(output->data, 0, output->size * sizeof(float));
        TIMING_FUNC_END();
        return;
    }

    const float* W_data = (const float*)weight->data;
    float* out_data = (float*)output->data;

    for (int n = 0; n < N; n++) {
        const float* in_n = (const float*)input->data + (int64_t)n * Ci * Hi * Wi;
        float* out_n = out_data + (int64_t)n * Co * OH * OW;

        char tr_t = 'T', tr_n = 'N';
        int m_blas = col_h, n_blas = col_w, k_blas = Ci;
        float alpha = 1.0f, beta_v = 0.0f;
        int lda = col_h, ldb = col_w, ldc = col_h;
        sgemm_(&tr_n, &tr_t, &m_blas, &n_blas, &k_blas,
               &alpha, W_data, &lda, in_n, &ldb,
               &beta_v, col_buf, &ldc);

        col2im(col_buf, Co, Hi, Wi, KH, KW, pad_h, pad_w, stride_h, stride_w, OH, OW, out_n);

        if (bias) {
            const float* b_data = (const float*)bias->data;
            #pragma omp parallel for num_threads(ctx->num_threads)
            for (int c = 0; c < Co; c++) {
                float bv = b_data[c];
                float* row = out_n + (int64_t)c * OH * OW;
                for (int i = 0; i < OH * OW; i++)
                    row[i] += bv;
            }
        }
    }
    free(col_buf);
    TIMING_FUNC_END();
}

#else
#error "No conv implementation selected. Please define USE_ONEDNN, USE_SWDNN, ARCH_920F, or ARCH_X86"
#endif
