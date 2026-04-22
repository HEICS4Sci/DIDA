#include <iostream>
#include <arm_bf16.h>
#include <cmath>
#include <algorithm>
#include "omp.h"
#include <chrono>
#include <cfloat>
#include <random>
#include <cstring>


#define block_q 128
#define block_kv 128
#define data_min -3.3895313892515355e+38
#define SVL_fp32 16
#define SVL_bf16 32
#define log2e 1.4426950408889634

void pack_pair_logits_grid(bfloat16_t* pair_logits_ori, float* pair_logits_r, int nblock_q, int nblock_kv, int H, int Nq, int Nkv);
void _flash_attention_core_bf16_hd64(const int B, const int H, const int N, const int D, bfloat16_t* q, bfloat16_t* k, bfloat16_t* v, bfloat16_t* out, float* bias_r, float scale, float m_min);