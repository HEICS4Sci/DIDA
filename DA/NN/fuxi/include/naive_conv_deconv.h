#ifndef NAIVE_CONV_DECONV_H
#define NAIVE_CONV_DECONV_H
#include "dnnl.hpp"
using namespace dnnl;
void naive_conv(memory &input, memory &weights, memory &bias, memory &output);
void naive_deconv(memory &input_mem, memory &weights1_mem, memory &weights2_mem, memory &bias1_mem, memory &bias2_mem, memory &output_mem, int OC1, int OC2);

#endif