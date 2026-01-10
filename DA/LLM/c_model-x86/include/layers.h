//#include "dnn.h"

#ifndef IMG_SIZE
#define IMG_SIZE_X 1440
#define IMG_SIZE_Y 721
#endif
#ifndef D_MODEL
#define D_MODEL 96
#endif
#define PATCH_SIZE 16
#define IN_CHANNELS 69
#define OUT_CHANNELS 3
#define PATCHES_PER_ROW (IMG_SIZE_X / PATCH_SIZE)
#define PATCHES_PER_COL (IMG_SIZE_Y / PATCH_SIZE)
#define NUM_PATCHES ((IMG_SIZE_X / PATCH_SIZE) * (IMG_SIZE_Y / PATCH_SIZE))
#define D_FF 96
#define N_HEADS 16
#define D_K (D_MODEL / N_HEADS)

typedef struct param_t{
    float *W_cn; float *b_cn; float *W_Q; float *b_Q; float *W_K; float *b_K;
    float *W_V; float *b_V; float *W_O; float *b_O; float *W_1; float *b_1;
    float *W_2; float *b_2; float *W_fc; float *b_fc;
} param_set;

param_set *param;

/*
struct dnn4DTensorStruct
{   
    int N;
    int C;
    int H;
    int W;
    float * data;
};
typedef struct dnn4DTensorStruct dnn4DTensor;
typedef struct dnn4DTensorStruct * dnn4DTensor_t;

struct dnnReadDataStruct
{
    char * filename;
    int read_len;
    float * data;
};
typedef struct dnnReadDataStruct dnnReadData;
typedef struct dnnReadDataStruct * dnnReadData_t;

struct ConvParaStruct
{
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
};    
typedef struct ConvParaStruct ConvPara;
typedef struct ConvParaStruct *ConvPara_t;


//int64_t buffer_malloc_size = 233880192+257245184;
//float *buffer_ptr;
int Dilation=1;
int Group=1;
float alpha, beta;
double epsilon, ExponentialAverageFactor;
dnnTensorFormat_t format;         
dnnDataType_t dataType;
dnnConvolutionMode_t mode;
dnnConvolutionFwdAlgo_t algo;
dnnNanPropagation_t maxpoolingNanOpt;
dnnPoolingMode_t pooling_mode;
dnnHandle_t handle = NULL;
dnnTensorDescriptor_t xDesc = NULL;
dnnTensorDescriptor_t yDesc = NULL;
dnnTensorDescriptor_t bDesc = NULL;
dnnFilterDescriptor_t wDesc = NULL;
dnnConvolutionDescriptor_t convDesc = NULL;
dnnBatchNormMode_t bnmode;
dnnTensorDescriptor_t bnScaleBiasMeanVarDesc = NULL;
dnnPoolingDescriptor_t poolingDesc = NULL;

void comp_outshape(int Hi, int Wi, int Khw, int Pad, int Stride, int *Ho, int *Wo){
    *Ho = (Hi + Pad*2-Dilation*(Khw-1)-1)/Stride + 1; 
    *Wo = (Wi + Pad*2-Dilation*(Khw-1)-1)/Stride + 1; 
}    

void get_conv_block_size(const ConvPara_t p, const float *ptr, int64_t ptr_malloc_size, int64_t *im2col_malloc_size, int64_t *gemm_malloc_size, float **gemm_malloc_ptr, float **im2col_malloc_ptr);

void conv2d(dnn4DTensor_t Input, dnn4DTensor_t Output, float* Weight, float* Bias, int Ci, int Co, int Khw, int Pad);

void BatchNorm2d(dnn4DTensor_t Input, dnn4DTensor_t Output, float *Weight, float *Bias, float *Mean, float *Var);

void ConCat(dnn4DTensor_t Input1, dnn4DTensor_t Input2, dnn4DTensor_t Output);

void MaxPool2d(dnn4DTensor_t Input, dnn4DTensor_t Output, int Khw);

void Upsample(dnn4DTensor_t Input, dnn4DTensor_t Output);

void SiLU(dnn4DTensor_t Input, dnn4DTensor_t Output);

void Block_head(dnn4DTensor_t Input, dnn4DTensor_t Output, dnnReadData_t Weight, dnnReadData_t Bias, dnnReadData_t Mean, dnnReadData_t Var, int Ci, int Co);

void Block(dnn4DTensor_t Input, dnn4DTensor_t Output, dnnReadData_t Weight, dnnReadData_t Bias, dnnReadData_t Mean, dnnReadData_t Var, int Ci, int Co);

void ComplexUnet(dnn4DTensor_t Input, dnn4DTensor_t Output, dnnReadData_t Weight, dnnReadData_t Bias, dnnReadData_t Mean, dnnReadData_t Var);
*/

void CNN_predict(float* input, int N, int C, int H, int W, float* output, int index);
