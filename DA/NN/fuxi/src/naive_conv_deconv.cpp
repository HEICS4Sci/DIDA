#include "naive_conv_deconv.h"
#include <iostream>
#include <omp.h>
using namespace std;

void naive_conv(memory &input_mem, memory &weights_mem, memory &bias_mem, memory &output_mem) {

    auto input_dims = input_mem.get_desc().get_dims();
    auto weight_dims = weights_mem.get_desc().get_dims();
    auto output_dims = output_mem.get_desc().get_dims();

    const int IN_C = input_dims[1];
    const int IN_H = input_dims[2];
    const int IN_W = input_dims[3];

    const int OUT_C = output_dims[1];
    const int K = weight_dims[2];
    const int STRIDE = weight_dims[3];

    const int OUT_H = output_dims[2];
    const int OUT_W = output_dims[3];

    float *input = reinterpret_cast<float*>(input_mem.get_data_handle());
    float *weight = reinterpret_cast<float*>(weights_mem.get_data_handle());
    float *bias = reinterpret_cast<float*>(bias_mem.get_data_handle());
    float *output = reinterpret_cast<float*>(output_mem.get_data_handle());

    #pragma omp parallel for schedule(dynamic)
    for (int oc = 0; oc < OUT_C; ++oc) {
        for (int oh = 0; oh < OUT_H; ++oh) {
            for (int ow = 0; ow < OUT_W; ++ow) {
                
                float sum = 0.0; // 使用 double 累加可以减少中间过程的精度损失，视误差分析需求而定
                int ih_base = oh * STRIDE;
                int iw_base = ow * STRIDE;

                for (int ic = 0; ic < IN_C; ++ic) {
                    for (int kh = 0; kh < K; ++kh) {
                        for (int kw = 0; kw < K; ++kw) {
                            // 索引计算：确保与 Python/Numpy 的 (C, H, W) 格式一致
                            float val = input[(ic * IN_H * IN_W) + ((ih_base + kh) * IN_W) + (iw_base + kw)];
                            float w = weight[(((oc * IN_C + ic) * K) + kh) * K + kw];
                            sum += (float)val * (float)w;
                        }
                    }
                }
                output[(oc * OUT_H * OUT_W) + (oh * OUT_W) + ow] = (float)(sum + (float)bias[oc]);
            }
        }
        if (omp_get_thread_num() == 0 && oc % 10 == 0) {
            printf("\r进度: %d/%d 通道已完成", oc, OUT_C);
            fflush(stdout);
        }
    }

}

void naive_deconv(memory &input_mem, memory &weights1_mem, memory &weights2_mem, memory &bias1_mem, memory &bias2_mem, memory &output_mem, int OC1, int OC2) {
    int OC_TOTAL = OC1 + OC2;
    auto input_dims = input_mem.get_desc().get_dims();
    auto weight1_dims = weights1_mem.get_desc().get_dims();
    auto weight2_dims = weights2_mem.get_desc().get_dims();
    auto output_dims = output_mem.get_desc().get_dims();
    const int N = input_dims[0];
    const int IC = input_dims[1];
    const int IH = input_dims[2];
    const int IW = input_dims[3];
    const int OH = output_dims[2];
    const int OW = output_dims[3];
    const int KH = weight1_dims[2];
    const int KW = weight1_dims[3];
    const int stride = 9;
    const int pad = 1;
    float *input = reinterpret_cast<float*>(input_mem.get_data_handle());
    float *weight1 = reinterpret_cast<float*>(weights1_mem.get_data_handle());
    float *weight2 = reinterpret_cast<float*>(weights2_mem.get_data_handle());
    float *bias1 = reinterpret_cast<float*>(bias1_mem.get_data_handle());
    float *bias2 = reinterpret_cast<float*>(bias2_mem.get_data_handle());
    float *output = reinterpret_cast<float*>(output_mem.get_data_handle());

    // 1. 初始化 Bias
    // 去掉 collapse(2)，因为中间有逻辑处理
    #pragma omp parallel for
    for (int oc = 0; oc < OC_TOTAL; ++oc) {
        float b = (oc < OC1) ? bias1[oc] : bias2[oc - OC1];
        float* current_out_plane = output + (size_t)oc * OH * OW;
        for (int i = 0; i < OH * OW; ++i) {
            current_out_plane[i] = b;
        }
    }

    // 2. 执行计算 (NCHW 布局优化)
    #pragma omp parallel for schedule(dynamic)
    for (int oc = 0; oc < OC_TOTAL; ++oc) {
        bool is_g1 = (oc < OC1);
        int local_oc = is_g1 ? oc : (oc - OC1);
        int cur_group_oc = is_g1 ? OC1 : OC2;
        const float* weight_base = is_g1 ? weight1 : weight2;
        float* out_ptr = output + oc * OH * OW;

        for (int ic = 0; ic < IC; ++ic) {
            const float* in_ptr = input + ic * IH * IW;
            const float* w_ptr = weight_base + (ic * cur_group_oc + local_oc) * KH * KW;

            for (int ih = 0; ih < IH; ++ih) {
                for (int iw = 0; iw < IW; ++iw) {
                    float val = in_ptr[ih * IW + iw];
                    if (val == 0.0f) continue;

                    int oh_s = ih * stride - pad;
                    int ow_s = iw * stride - pad;

                    for (int kh = 0; kh < KH; ++kh) {
                        int oh = oh_s + kh;
                        if (oh >= 0 && oh < OH) {
                            for (int kw = 0; kw < KW; ++kw) {
                                int ow = ow_s + kw;
                                if (ow >= 0 && ow < OW) {
                                    out_ptr[oh * OW + ow] += val * w_ptr[kh * KW + kw];
                                }
                            }
                        }
                    }
                }
            }
        }
        if (omp_get_thread_num() == 0 && oc % 10 == 0) {
            printf("\r进度: %d/%d 通道已完成", oc, OC_TOTAL);
            fflush(stdout);
        }
    }
}