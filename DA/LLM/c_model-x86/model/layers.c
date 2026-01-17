#include <sys/time.h>                                                                                                                 
#include <time.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
//#include "dnn.h"
#include "layers.h"
//#include "utils.h"

/*
extern dnn4DTensor_t Temp1, Temp2, Temp3, Temp4;
extern dnnReadData bias_data[SAMPLE_NUM][BIAS_LEN];
extern dnnReadData weight_data[SAMPLE_NUM][WEIGHT_LEN];
extern dnnReadData mean_data[SAMPLE_NUM][MEAN_LEN];
extern dnnReadData var_data[SAMPLE_NUM][VAR_LEN];
extern dnn4DTensor_t Encode[4];
extern int64_t buffer_size;
extern float *buffer_ptr;

struct timeval t1, t2;
double cost_time = 0;

void DNN_INIT(){
    format = DNN_TENSOR_NCHW;
    mode = DNN_CONVOLUTION;
    dataType = DNN_DATA_FLOAT;
    algo = DNN_CONVOLUTION_FWD_ALGO_IM2COL;
    maxpoolingNanOpt = DNN_PROPAGATE_NAN;
    pooling_mode = DNN_POOLING_MAX;
    dnnCreate(&handle);
    dnnCreateTensorDescriptor(&xDesc);
    dnnCreateTensorDescriptor(&yDesc);
    dnnCreateTensorDescriptor(&bDesc);
    dnnCreateFilterDescriptor(&wDesc);
    dnnCreateConvolutionDescriptor(&convDesc);
    dnnSetConvolutionGroupCount(convDesc, Group);
    bnmode = DNN_BATCHNORM_SPATIAL;
    alpha = 1.0;
    beta = 0.0;
    epsilon=1e-5, ExponentialAverageFactor = 0.1;
    dnnCreateTensorDescriptor(&bnScaleBiasMeanVarDesc);
    dnnCreatePoolingDescriptor(&poolingDesc);
}
    

void get_conv_block_size(const ConvPara_t p, const float *ptr, int64_t ptr_malloc_size, int64_t *im2col_malloc_size, 
        int64_t *gemm_malloc_size, float **gemm_malloc_ptr, float **im2col_malloc_ptr)
{
    int64_t col_buffer_size = (p->Ci/p->group) * 1 * p->Kh * p->Kw * p->Ho * p->Wo; 
    int gemm_M = p->Co; 
    int gemm_N = p->Ho * p->Wo;
    int gemm_K = (p->Ci/p->group) * 1 * p->Kh * p->Kw; 
    int bM, bN, bK, kernel_type;
    get_blocks(gemm_M, gemm_N, gemm_K, &bM, &bN, &bK, &kernel_type);
    int Mend = ((gemm_M+bM-1)/bM)*bM;
    int Nend = ((gemm_N+bN-1)/bN)*bN;
    int Kend = ((gemm_K+bK-1)/bK)*bK;
    int64_t gemm_buffer_size = 0;
    if(Mend>gemm_M || Kend> gemm_K)gemm_buffer_size += Mend*Kend;
    if(Nend>gemm_N || Kend> gemm_K)gemm_buffer_size += Nend*Kend;
    if(Mend>gemm_M || Nend> gemm_N)gemm_buffer_size += Mend*Nend;
    *im2col_malloc_size = col_buffer_size;
    *gemm_malloc_size = gemm_buffer_size;
    assert(ptr_malloc_size>=(col_buffer_size+gemm_buffer_size));
    float* buffer_malloc_ptr = (float*)ptr;
    *im2col_malloc_ptr = buffer_malloc_ptr;
    *gemm_malloc_ptr = buffer_malloc_ptr + col_buffer_size;
}        

void conv2d(dnn4DTensor_t Input, dnn4DTensor_t Output, float* Weight, float *Bias, int Ci, int Co, int Khw, int Pad){

    //gettimeofday(&t1, NULL);
    int N, Hi, Wi;
    int Ho, Wo;
    int Stride = 1;
    N = Input->N;
    assert(Ci==(Input->C));
    Hi = Input->H;
    Wi = Input->W;
    comp_outshape(Hi, Wi, Khw, Pad, Stride, &Ho, &Wo);
    dnnSetTensor4dDescriptor(xDesc, format, dataType, N, Ci, Hi, Wi);
    dnnSetFilter4dDescriptor(wDesc, format, dataType, Co, Ci/Group, Khw, Khw);
    dnnSetTensor4dDescriptor(bDesc, format, dataType, 1, Co, 1, 1);
    dnnSetTensor4dDescriptor(yDesc, format, dataType, N, Co, Ho, Wo);
    dnnSetConvolution2dDescriptor(convDesc, Pad, Pad, Stride, Stride, Dilation, Dilation, mode, dataType);
    int64_t col_buffer_size, gemm_buffer_size;
    float *gemm_malloc_ptr, *im2col_malloc_ptr;
    ConvPara p;
    p.N = N; p.Ci = Ci; p.Hi = Hi; p.Wi = Wi;
    p.Co = Co; p.Ho = Ho; p.Wo = Wo; p.group = Group;
    p.Kh = Khw; p.Kw = Khw;
    get_conv_block_size(&p, buffer_ptr, buffer_size, &col_buffer_size, &gemm_buffer_size, &gemm_malloc_ptr, &im2col_malloc_ptr);
    assert(gemm_malloc_ptr!=NULL);
    assert(im2col_malloc_ptr!=NULL);
    Output->N = N;
    Output->C = Co;
    Output->H = Ho;
    Output->W = Wo;
    dnnConvolutionBiasForward_malloc(handle, &alpha, xDesc,Input->data, wDesc, Weight, bDesc, Bias, convDesc, algo, &beta, yDesc, Output->data, im2col_malloc_ptr, col_buffer_size, gemm_malloc_ptr, gemm_buffer_size);
    //master_conv_forward_f(Input->data, Weight, Output->data, N, Ci, Hi, Wi, Co, Ci, Khw, Khw, Group, Stride, Stride, Pad, Pad, Dilation, Dilation, Bias, 1);
    //gettimeofday(&t2, NULL);
    //cost_time  += TIME(t1,t2);
}    

void BatchNorm2d(dnn4DTensor_t Input, dnn4DTensor_t Output, float *Weight, float *Bias, float *Mean, float *Var){
    int N, C, H, W;
    N = Input->N;
    C = Input->C;
    H = Input->H;
    W = Input->W;

    dnnSetTensor4dDescriptor(xDesc, format, dataType, N, C, H, W);
    dnnSetTensor4dDescriptor(bnScaleBiasMeanVarDesc,format,dataType,1,C,1,1);
    Output->N = N;
    Output->C = C;
    Output->H = H;
    Output->W = W;

    dnnBatchNormalizationForwardInference(handle, bnmode, &alpha, &beta, xDesc, Input->data, xDesc, Output->data, bnScaleBiasMeanVarDesc, Weight, Bias, Mean, Var,epsilon); 

}    

void ConCat(dnn4DTensor_t Input1, dnn4DTensor_t Input2, dnn4DTensor_t Output){
    int N1,C1,H1,W1;
    int N2,C2,H2,W2;
    N1 = Input1->N; C1 = Input1->C; 
    H1 = Input1->H; W1 = Input1->W;
    N2 = Input2->N; C2 = Input2->C;
    H2 = Input2->H; W2 = Input2->W;
    assert(N1==N2 && H1==H2 && W1==W2);
    dnnSetTensor4dDescriptor(xDesc, format, dataType, N1, C1, H1, W1);
    dnnSetTensor4dDescriptor(yDesc, format, dataType, N2, C2, H2, W2);
    dnnSetTensor4dDescriptor(wDesc, format, dataType, N1, C1+C2, H2, W2);
    Output->N = N1;
    Output->C = C1+C2;
    Output->H = H1;
    Output->W = W1;
    cat_f(xDesc, Input1->data, yDesc, Input2->data, wDesc, Output->data, 1);
}    

void MaxPool2d(dnn4DTensor_t Input, dnn4DTensor_t Output, int Khw){
    int Pad = 0;
    int Stride = Khw;
    int N, C, H, W;
    int Ho,Wo;
    N = Input->N; C = Input->C;
    H = Input->H; W = Input->W;
    comp_outshape(H, W, Khw, Pad, Stride, &Ho, &Wo);
    Output->N = N; Output->C = C;
    Output->H = Ho; Output->W = Wo;

    dnnSetPooling2dDescriptor(poolingDesc, pooling_mode, maxpoolingNanOpt, Khw, Khw, Pad, Pad, Stride, Stride);
    dnnSetTensor4dDescriptor(xDesc, format, dataType, N, C, H, W);
    dnnSetTensor4dDescriptor(yDesc, format, dataType, N, C, Ho, Wo);
    dnnPoolingForward(handle, poolingDesc, &alpha, xDesc, Input->data, &beta, yDesc, Output->data);
}    

void Upsample(dnn4DTensor_t Input, dnn4DTensor_t Output){
    int N,C,H,W;
    N = Input->N; C = Input->C;
    H = Input->H; W = Input->W;
    Output->N = N; Output->C = C;
    Output->H = H*2; Output->W = W*2;
    dnnSetTensor4dDescriptor(xDesc, format, dataType, N, C, H, W);
    dnnSetTensor4dDescriptor(yDesc, format, dataType, N, C, H*2, W*2);
    float kk[2] = {2.0,2.0};
    upsample_f(kk,xDesc,Input->data,yDesc,Output->data);
}    

void SiLU(dnn4DTensor_t Input, dnn4DTensor_t Output){
    int N,C,H,W;
    N = Input->N; C = Input->C;
    H = Input->H; W = Input->W;
    Output->N = N; Output->C = C;
    Output->H = H; Output->W = W;
    silu_forward_f(Input->data, Output->data, N*C*H*W);
}    

void Block_head(dnn4DTensor_t Input, dnn4DTensor_t Output, dnnReadData_t Weight, dnnReadData_t Bias, dnnReadData_t Mean, dnnReadData_t Var, int Ci, int Co){
    conv2d(Input, Output, Weight[0].data, Bias[0].data, Ci, Co, 3, 1);
    BatchNorm2d(Output, Temp1, Weight[1].data, Bias[1].data, Mean[0].data, Var[0].data);
    SiLU(Temp1, Output);
    conv2d(Output, Temp1, Weight[2].data, Bias[2].data, Co, Co, 3, 1);//x1
    conv2d(Input, Temp2, Weight[3].data, Bias[3].data, Ci, Co, 3, 1);
    Output->N = Temp2->N;
    Output->C = Temp2->C;
    Output->H = Temp2->H;
    Output->W = Temp2->W;

    unsigned long len = Temp2->N * Temp2->C * Temp2->H * Temp2->W;
    add_f(Temp1->data, Temp2->data, Output->data, len); 
} 



void Block(dnn4DTensor_t Input, dnn4DTensor_t Output, dnnReadData_t Weight, dnnReadData_t Bias, dnnReadData_t Mean, dnnReadData_t Var, int Ci, int Co){
     BatchNorm2d(Input, Temp2, Weight[0].data, Bias[0].data, Mean[0].data, Var[0].data); 
     SiLU(Temp2, Temp1);
     conv2d(Temp1, Temp2, Weight[1].data, Bias[1].data, Ci, Co, 3,1);
     BatchNorm2d(Temp2, Temp1, Weight[2].data, Bias[2].data, Mean[1].data, Var[1].data);
     SiLU(Temp1, Temp2);
     conv2d(Temp2, Temp1, Weight[3].data, Bias[3].data, Co, Co, 3,1);//x1
     conv2d(Input, Temp2, Weight[4].data, Bias[4].data, Ci, Co, 3,1);

     Output->N = Temp2->N;
     Output->C = Temp2->C;
     Output->H = Temp2->H;
     Output->W = Temp2->W;
     unsigned long len = Temp2->N * Temp2->C * Temp2->H * Temp2->W;     
     add_f(Temp1->data, Temp2->data, Output->data, len);
}    

void ComplexUnet(dnn4DTensor_t Input, dnn4DTensor_t Output, dnnReadData_t Weight, dnnReadData_t Bias, dnnReadData_t Mean, dnnReadData_t Var){
    //Encode
    Block_head(Input, Encode[0], &Weight[0], &Bias[0], &Mean[0], &Var[0], 97,16);
    MaxPool2d(Encode[0], Temp3, 2);
    Block(Temp3, Encode[1], &Weight[4], &Bias[4], &Mean[1], &Var[1],16, 32);
    MaxPool2d(Encode[1], Temp3, 2);
    Block(Temp3, Encode[2], &Weight[9], &Bias[9], &Mean[3], &Var[3],32, 64);
    MaxPool2d(Encode[2], Temp3, 2);
    Block(Temp3, Encode[3], &Weight[14], &Bias[14], &Mean[5], &Var[5],64, 128);
    MaxPool2d(Encode[3], Temp3, 2);
    Block(Temp3, Temp4, &Weight[19], &Bias[19], &Mean[7], &Var[7],128, 256);
    //w25, B25, M9, V9

    //Decoder0
    Upsample(Temp4, Temp3);
    conv2d(Temp3, Temp4, Weight[24].data, Bias[24].data, 256, 128, 3,1);
    ConCat(Temp4, Encode[3], Temp3);

    Block(Temp3, Temp4, &Weight[25], &Bias[25], &Mean[9], &Var[9],256, 128);

    //Decoder1
    Upsample(Temp4, Temp3);
    conv2d(Temp3, Temp4, Weight[30].data, Bias[30].data, 128, 64, 3,1);
    ConCat(Temp4, Encode[2], Temp3);
    Block(Temp3, Temp4, &Weight[31], &Bias[31], &Mean[11], &Var[11], 128, 64);

    //Decoder2
    Upsample(Temp4, Temp3);
    conv2d(Temp3, Temp4, Weight[36].data, Bias[36].data, 64, 32, 3,1);
    ConCat(Temp4, Encode[1], Temp3);
    Block(Temp3, Temp4, &Weight[37], &Bias[37], &Mean[13], &Var[13], 64, 32);

    //Decoder3
    Upsample(Temp4, Temp3);
    conv2d(Temp3, Temp4, Weight[42].data, Bias[42].data, 32, 16, 3,1);
    ConCat(Temp4, Encode[0], Temp3);
    Block(Temp3, Temp4, &Weight[43], &Bias[43], &Mean[15], &Var[15], 32, 16);
    
    //Head
    conv2d(Temp4, Temp3, Weight[48].data, Bias[48].data, 16, 1, 1,0);
    int64_t len = Temp3->N * Temp3->C * Temp3->H * Temp3->W;
    add_f(Temp3->data, Input->data, Output->data, len);
    //printf("UPSAMPLE time %lf \n", cost_time); 
}
*/

void convolution2d(float *input, float *output, float *kernel, float *bias, int in_channels, int out_channels, int patch_size) {
    int patch_idx = 0;
    for (int i = 0; i < IMG_SIZE_X; i += patch_size) {
        for (int j = 0; j < IMG_SIZE_Y; j += patch_size) {
            for (int k = 0; k < out_channels; k++) {
                float result = bias[k]; 
                for (int ci = 0; ci < in_channels; ci++) {
                    for (int x = 0; x < patch_size; x++) {
                        for (int y = 0; y < patch_size; y++) {
                            int img_x = i + x;
                            int img_y = j + y;
                            int input_idx = (ci * IMG_SIZE_X * IMG_SIZE_Y) + (img_x * IMG_SIZE_Y + img_y);
                            int kernel_idx = (k * in_channels * patch_size * patch_size) + (ci * patch_size * patch_size) + (x * patch_size + y);
                            result += input[input_idx] * kernel[kernel_idx];
                        }
                    }
                }
                output[patch_idx++] = result;
            }
        }
    }
}

void patch_embedding(float *img, float *output, float *kernel, float *bias) {
    int out_channels = D_MODEL;
    int in_channels = IN_CHANNELS;
    int patch_size = PATCH_SIZE;

    convolution2d(img, output, kernel, bias, in_channels, out_channels, patch_size);
}

void matmul(float *A, float *B, float *C, int M, int K, int N, int transpose) {
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            C[i * N + j] = 0;
            for (int k = 0; k < K; k++) {
                if (transpose == 1) C[i * N + j] += A[i * K + k] * B[j * K + k];
                else C[i * N + j] += A[i * K + k] * B[k * N + j];
            }
        }
    }
}

void matmul_and_divide(float *A, float *B, float *C, int M, int K, int N, int transpose, float scale_factor) {
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            C[i * N + j] = 0;
            for (int k = 0; k < K; k++) {
                if (transpose == 1) C[i * N + j] += A[i * K + k] * B[j * K + k] / scale_factor;
                else C[i * N + j] += A[i * K + k] * B[k * N + j] / scale_factor;
            }
        }
    }
}

void softmax(float *A, int rows, int cols) {
    for (int i = 0; i < rows; i++) {
        float sum = 0;
        for (int j = 0; j < cols; j++) {
            sum += exp(A[i * cols + j]);
        }
        for (int j = 0; j < cols; j++) {
            A[i * cols + j] = exp(A[i * cols + j]) / sum;
        }
    }
}

void add(float *A, float *B, float *C, int rows, int cols) {
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            C[i * cols + j] = A[i * cols + j] + B[j];
        }
    }
}

void add_matrix(float *A, float *B, float *C, int size) {
    for (int i = 0; i < size; i++) {
        C[i] = A[i] + B[i];
    }
}

void relu(float *A, int size) {
    for (int i = 0; i < size; i++) {
        A[i] = fmax(0, A[i]);
    }
}

void feed_forward(float *X, float *output, float *W1, float *b1, float *W2, float *b2) {
    float *intermediate = (float*)calloc(NUM_PATCHES * D_FF, sizeof(float));
    matmul(X, W1, intermediate, NUM_PATCHES, D_MODEL, D_FF, 1);
    add(intermediate, b1, intermediate, NUM_PATCHES, D_FF);
    relu(intermediate, NUM_PATCHES * D_FF);
    matmul(intermediate, W2, output, NUM_PATCHES, D_FF, D_MODEL, 1);
    add(output, b2, output, NUM_PATCHES, D_MODEL);
    free(intermediate);
}

void multi_head_attention(float *X, float *output, float *W_Q, float *b_Q, float *W_K, float *b_K, float *W_V, float *b_V, float *W_O, float *b_O) {

    float *Q = (float*)calloc(NUM_PATCHES * D_MODEL, sizeof(float));
    float *K = (float*)calloc(NUM_PATCHES * D_MODEL, sizeof(float));
    float *V = (float*)calloc(NUM_PATCHES * D_MODEL, sizeof(float));
    float *Q_heads = (float*)calloc(N_HEADS * NUM_PATCHES * D_K, sizeof(float));
    float *K_heads = (float*)calloc(N_HEADS * NUM_PATCHES * D_K, sizeof(float));
    float *V_heads = (float*)calloc(N_HEADS * NUM_PATCHES * D_K, sizeof(float));
    int alloc_size = (int) (N_HEADS) * NUM_PATCHES * NUM_PATCHES;
    float *attn_scores = (float*)calloc(alloc_size, sizeof(float));
    float *attn_v_output = (float*)calloc(NUM_PATCHES * D_MODEL, sizeof(float));
    float *attn_transpose = (float*)calloc(NUM_PATCHES * D_MODEL, sizeof(float));

    matmul(X, W_Q, Q, NUM_PATCHES, D_MODEL, D_MODEL, 1);
    add(Q, b_Q, Q, NUM_PATCHES, D_MODEL);
    matmul(X, W_K, K, NUM_PATCHES, D_MODEL, D_MODEL, 1);
    add(K, b_K, K, NUM_PATCHES, D_MODEL);
    matmul(X, W_V, V, NUM_PATCHES, D_MODEL, D_MODEL, 1);
    add(V, b_V, V, NUM_PATCHES, D_MODEL);

    // Reshape Q, K, V for multi-head attention
    for (int head = 0; head < N_HEADS; head++) {
        for (int patch = 0; patch < NUM_PATCHES; patch++) {
            for (int d = 0; d < D_K; d++) {
                Q_heads[head * NUM_PATCHES * D_K + patch * D_K + d] = Q[patch * D_MODEL + head * D_K + d];
                K_heads[head * NUM_PATCHES * D_K + patch * D_K + d] = K[patch * D_MODEL + head * D_K + d];
                V_heads[head * NUM_PATCHES * D_K + patch * D_K + d] = V[patch * D_MODEL + head * D_K + d];
            }
        }
    }

    for (int head = 0; head < N_HEADS; head++) 
        matmul_and_divide(Q_heads + head * NUM_PATCHES * D_K, K_heads + head * NUM_PATCHES * D_K, attn_scores + head * NUM_PATCHES * NUM_PATCHES, NUM_PATCHES, D_K, NUM_PATCHES, 1, sqrt(D_K));

    softmax(attn_scores, N_HEADS * NUM_PATCHES, NUM_PATCHES);
    
    for (int head = 0; head < N_HEADS; head++) 
        matmul(attn_scores + head * NUM_PATCHES * NUM_PATCHES, V_heads + head * NUM_PATCHES * D_K, attn_v_output + head * NUM_PATCHES * D_K, NUM_PATCHES, NUM_PATCHES, D_K, 0);

    for (int head = 0; head < N_HEADS; head++) 
        for (int np = 0; np < NUM_PATCHES; np++) 
            for (int dk = 0; dk < D_K; dk++) 
                attn_transpose[np * D_MODEL + head * D_K + dk] = attn_v_output[head * NUM_PATCHES * D_K + np * D_K + dk];

    matmul(attn_transpose, W_O, output, NUM_PATCHES, D_MODEL, D_MODEL, 1);
    add(output, b_O, output, NUM_PATCHES, D_MODEL);
    free(Q); free(K); free(V); free(Q_heads); free(K_heads); free(V_heads); free(attn_scores); free(attn_v_output); free(attn_transpose);
}

void inverse_patch_embedding(float *x, float *output, float *W_fc, float *b_fc) {

    float *fc_output = (float*)calloc(NUM_PATCHES * PATCH_SIZE * PATCH_SIZE * OUT_CHANNELS, sizeof(float));
    matmul(x, W_fc, fc_output, NUM_PATCHES, D_MODEL, PATCH_SIZE * PATCH_SIZE * OUT_CHANNELS, 1);
    add(fc_output, b_fc, fc_output, NUM_PATCHES, PATCH_SIZE * PATCH_SIZE * OUT_CHANNELS);

    for (int b = 0; b < OUT_CHANNELS; b++) {
        for (int a1 = 0; a1 < PATCHES_PER_ROW; a1++) {
            for (int c1 = 0; c1 < PATCH_SIZE; c1++) {
                for (int a2 = 0; a2 < PATCHES_PER_COL; a2++) {
                    for (int c2 = 0; c2 < PATCH_SIZE; c2++) {
                        int src_index = b * PATCH_SIZE * PATCH_SIZE + a1 * PATCHES_PER_ROW * OUT_CHANNELS * PATCH_SIZE * PATCH_SIZE + c1 * PATCH_SIZE + a2 * OUT_CHANNELS * PATCH_SIZE * PATCH_SIZE + c2;
                        int dst_index = b * PATCHES_PER_ROW * PATCH_SIZE * PATCHES_PER_COL * PATCH_SIZE + a1 * PATCH_SIZE * PATCHES_PER_ROW * PATCH_SIZE + c1 * PATCHES_PER_ROW * PATCH_SIZE + a2 * PATCH_SIZE + c2;
                        output[dst_index] = fc_output[src_index];
                    }
                }
            }
        }
    }

    free(fc_output);
}

void llm_model (float* input, float* output, int rank, int size) {
    if (rank == 0) {
        float *patches = (float*)calloc(NUM_PATCHES * D_MODEL, sizeof(float)); 
        float *attn_output = (float*)calloc(NUM_PATCHES * D_MODEL, sizeof(float));
        float *ffn_output = (float*)calloc(NUM_PATCHES * D_MODEL, sizeof(float));

        patch_embedding(input, patches, param->W_cn, param->b_cn);
        multi_head_attention(patches, attn_output, param->W_Q, param->b_Q, param->W_K, param->b_K, param->W_V, param->b_V, param->W_O, param->b_O);
        add_matrix(patches, attn_output, attn_output, NUM_PATCHES * D_MODEL); 
        feed_forward(attn_output, ffn_output, param->W_1, param->b_1, param->W_2, param->b_2);
        add_matrix(attn_output, ffn_output, ffn_output, NUM_PATCHES * D_MODEL); 
        inverse_patch_embedding(ffn_output, output, param->W_fc, param->b_fc);
    }
}


void CNN_predict(float* input, int N, int C, int H, int W, float* output, int index){
    int sz;
    sz = N*C*H*W;
   
    llm_model(input, output, index, sz);

}    
