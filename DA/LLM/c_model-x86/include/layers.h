#include "dnn.h"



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

void CNN_predict(float* input, int N, int C, int H, int W, float* output, int index);
