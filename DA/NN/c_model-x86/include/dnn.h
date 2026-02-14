/*
 * Created by Huangzq at 2020/03/13
 *
 */
#include <sys/time.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#define TIME(a,b) (1.0*((b).tv_sec-(a).tv_sec)+0.000001*((b).tv_usec-(a).tv_usec))

#if !defined(DNN_H_)
#define DNN_H_

#if defined (__cplusplus)
extern "C" {
#endif

struct dnnHandleStruct
{
    int dnn_num_mpe;
    int dnn_num_spe;
};
typedef struct dnnHandleStruct dnnHandle;
typedef struct dnnHandleStruct * dnnHandle_t;

/*
 * DNN return codes
 */
enum dnnStatusEnum
{
    DNN_STATUS_SUCCESS    			=   0,  //正常返回
    DNN_STATUS_ALLOC_FAILED   		=   1,  //申请空间异常  
    DNN_STATUS_BAD_PARAM  			=   2,  //参数异常
    DNN_STATUS_INTERNAL_ERROR 		=   3,  //函数内部错误
    DNN_STATUS_NOT_SUPPORTED   		=   4,	//功能尚未支持
    DNN_STATUS_RUNTIME_FP_OVERFLOW    =   5,  //浮点溢出
    DNN_STATUS_NOT_INITIALIZED    	=   6,  //dnn未进行初始化
};
typedef enum dnnStatusEnum dnnStatus_t; 

/* human-readable error messages */

inline const char * dnnGetErrorString	(dnnStatus_t status){
	switch (status) {
		case DNN_STATUS_SUCCESS:
			return "DNN_STATUS_SUCCESS";
		case DNN_STATUS_ALLOC_FAILED:
			return "DNN_STATUS_ALLOC_FAILED";
		case DNN_STATUS_BAD_PARAM:
			return "DNN_STATUS_BAD_PARAM";
		case DNN_STATUS_INTERNAL_ERROR:
			return "DNN_STATUS_INTERNAL_ERROR";
		case DNN_STATUS_NOT_SUPPORTED:
			return "DNN_STATUS_NOT_SUPPORTED";
		case DNN_STATUS_RUNTIME_FP_OVERFLOW:
			return "DNN_STATUS_NOT_INITIALIZED";
		default:
			return "Unknown dnn error number";
	}
}

dnnStatus_t dnnCreate	(dnnHandle_t *handle); //To be Done, Marked by Huangzq at 10:25 am 2019/03
dnnStatus_t dnnDestroy	(dnnHandle_t handle); //To be Done, Marked by Huangzq at 10:25 am 2019/03

/*
 *	DNN data type
 */
enum dnnDataTypeEnum
{
    DNN_DATA_FLOAT    =   0,
    DNN_DATA_DOUBLE   =   1,
    DNN_DATA_HALF 	=   2,
    DNN_DATA_INT 	=   3,
    DNN_DATA_CHAR 	=   4,
    DNN_DATA_INT8x4	=   5,	//For TensorFormat NCHW_VECT_C only
};
typedef enum dnnDataTypeEnum dnnDataType_t;

/*
 *	DNN propagate Nan
 */
enum dnnNanPropagationEnum
{
   DNN_NOT_PROGATE_NAN    =   0,  //Nan numbers are not propagated
   DNN_PROPAGATE_NAN  	=   1,  //Nan numbers are propagated
};
typedef enum dnnNanPropagationEnum dnnNanPropagation_t;

/*
 *	DNN Tensor Format
 */
enum dnnTensorFormatEnum
{
    DNN_TENSOR_NCHW   =   0,	/* row major (wStride = 1, hStride = w) */
    DNN_TENSOR_NHWC   =   1,  /* feature maps interleaved ( cStride = 1 )*/
    DNN_TENSOR_NCHW_VECT_C    =   2,  /* each image point is vector of element of C : the length of the vector is carried by the data type*/
};
typedef enum dnnTensorFormatEnum dnnTensorFormat_t;
/**/
/*
 *	DNN Tensor Descriptor
 */
struct dnnTensorDescriptorStruct
{
    dnnTensorFormat_t format;
    dnnDataType_t dataType;
	unsigned long len;
    //4d tensor
    int n;
    int c;
    int h;
    int w;
    int nStride;
    int cStride;
    int hStride;
    int wStride;
    //Nd tensor
    int nbDims;
    int * dims;
    int * strides;
};
typedef struct dnnTensorDescriptorStruct dnnTensorDescriptor;
typedef struct dnnTensorDescriptorStruct * dnnTensorDescriptor_t;

/* Maximum supported number of tensor dimensions */
#define DNN_DIM_MAX 8

/* Create an instance of a generic Tensor descriptor */
dnnStatus_t dnnCreateTensorDescriptor(
					dnnTensorDescriptor_t            *tensorDesc );
dnnStatus_t dnnSetTensor4dDescriptor(
					dnnTensorDescriptor_t			tensorDesc,
					dnnTensorFormat_t			format,
					dnnDataType_t				dataType,	/* image data type*/
					int 					n,	 	/* number of inputs (batch size) */
					int 					c,		/* number of input feature maps */
					int 					h,		/* height of input section */
					int					w); 		/* width of input section */

dnnStatus_t dnnSetTensor4dDescriptorEx(
					dnnTensorDescriptor_t			tensorDesc,
					dnnDataType_t				dataType, /* image data type */
					int					n,	  /* number of inputs (batcch size) */
	                		int                                 	c,        /* number of input feature maps */
                    			int                                 	h,        /* height of input section */
                    			int                                 	w,        /* width of input section */
                    			int                                 	nStride,
                    			int                                 	cStride,
                    			int                                 	hStride,
                    			int                                 	wStride );

dnnStatus_t dnnGetTensor4dDescriptor(
                    const dnnTensorDescriptor_t       tensorDesc,
                    dnnDataType_t                    *dataType, /* image data type */
					unsigned long					   *len,
                    int                                *n,        /* number of inputs (batch size) */
                    int                                *c,        /* number of input feature maps  */
                    int                                *h,        /* height of input section */
                    int                                *w,        /* width of input section */
                    int                                *nStride,
                    int                                *cStride,
                    int                                *hStride,
                    int                                *wStride );

dnnStatus_t dnnSetTensorNdDescriptor(
                    dnnTensorDescriptor_t             tensorDesc,
                    dnnDataType_t                     dataType,
                    int                                 nbDims,
                    const int *                         dimA,
                    const int *                         strideA );

/*
dnnStatus_t dnnSetTensorNdDescriptorEx(								//Not mentioned in the user mannual
                    dnnTensorDescriptor_t             tensorDesc,
                    dnnTensorFormat_t                 format,
                    dnnDataType_t                     dataType,
                    int                                 nbDims,
                    const int *                         dimA );
*/

dnnStatus_t dnnGetTensorNdDescriptor(
                    const dnnTensorDescriptor_t       tensorDesc,
                    int                                 nbDimsRequested,
                    dnnDataType_t                    *dataType,
					unsigned long					   *len,
                    int                                *nbDims,
                    int                                *dimA,
                    int                                *strideA );

dnnStatus_t dnnGetTensorSizeInBytes(
                    const dnnTensorDescriptor_t       tensorDesc,
                    size_t                              *size);

/* PixelOffset( n, c, h, w ) = n *input_stride + c * feature_stride + h * h_stride + w * w_stride

   1)Example of all images in row major order one batch of features after the other (with an optional padding on row)
   input_stride :  c x h x h_stride
   feature_stride : h x h_stride
   h_stride  :  >= w  ( h_stride = w if no padding)
   w_stride  : 1


   2)Example of all images in row major with features maps interleaved
   input_stride :  c x h x h_stride
   feature_stride : 1
   h_stride  :  w x c
   w_stride  : c

   3)Example of all images in column major order one batch of features after the other (with optional padding on column)
   input_stride :  c x w x w_stride
   feature_stride : w x w_stride
   h_stride  :  1
   w_stride  :  >= h

*/

/* Destroy an instance of Tensor4d descriptor */
dnnStatus_t dnnDestroyTensorDescriptor(
                                dnnTensorDescriptor_t             tensorDesc );

dnnStatus_t dnnTransformTensor(
				dnnHandle_t			handle,
				const void	       	       *alpha,
				const dnnTensorDescriptor_t	xDesc,
				const void		       *x,
				const void		       *beta,
				const dnnTensorDescriptor_t	yDesc,
				void			       *y);

/* Set all values of a tensor to a given value : y[i] = value[0] */
dnnStatus_t dnnSetTensor(
                    dnnHandle_t                       handle,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y,
                    const void                         *valuePtr );

/* Scale all values of a tensor by a given factor : y[i] = alpha * y[i] */
dnnStatus_t dnnScaleTensor(
                    dnnHandle_t                       handle,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y,
                    const void                         *alpha );

/***************************Furture Task 2***********************/
/* Tensor Bias addition : C = alpha * A + beta * C  */
dnnStatus_t dnnAddTensor(
                                dnnHandle_t                       handle,
                                const void                         *alpha,
                                const dnnTensorDescriptor_t       aDesc,
                                const void                         *A,
                                const void                         *beta,
                                const dnnTensorDescriptor_t       cDesc,
                                void                               *C );

/*
 * DNN OpTensor op type
 */
enum dnnOpTensorOpEnum
{
	DNN_OP_TENSOR_ADD = 0,
	DNN_OP_TENSOR_MUL = 1,
	DNN_OP_TENSOR_MIN = 2,
	DNN_OP_TENSOR_MAX = 3,
	DNN_OP_TENSOR_SQRT = 4,
	DNN_OP_TENSOR_NOT = 5,
};
typedef enum dnnOpTensorOpEnum dnnOpTensorOp_t;

struct dnnOpTensorDescriptorStruct
{
	dnnOpTensorOp_t 	opTensorOp;
	dnnDataType_t		opTensorCompType;
	dnnNanPropagation_t	opTensorNanOpt;
};
typedef struct dnnOpTensorDescriptorStruct dnnOpTensorDescriptor;
typedef struct dnnOpTensorDescriptorStruct * dnnOpTensorDescriptor_t;

dnnStatus_t dnnCreateOpTensorDescriptor(
	dnnOpTensorDescriptor_t      *opTensorDesc);

dnnStatus_t dnnSetOpTensorDescriptor(
	dnnOpTensorDescriptor_t	opTensorDesc,
	dnnOpTensorOp_t		opTensorOp,
	dnnDataType_t			opTensorCompType,
	dnnNanPropagation_t		opTensorNanOpt);

dnnStatus_t dnnGetOpTensorDescriptor(
	const dnnOpTensorDescriptor_t opTensorDesc,
	dnnOpTensorOp_t	       *opTensorOp,
	dnnDataType_t		       *opTensorCompType,
	dnnNanPropagation_t	       *opTensorNanOpt);

dnnStatus_t dnnDestroyOpTensorDescriptor(
	dnnOpTensorDescriptor_t	opTensorDesc);

/* Tensor operation : C = op( alpha1 * A, alpha2 * B ) + beta * C */
/* B tensor is ignored for CUDNN_OP_TENSOR_SQRT, CUDNN_OP_TENSOR_NOT. */
dnnStatus_t dnnOpTensor(
	dnnHandle_t			handle,
	const dnnOpTensorDescriptor_t	opTensorDesc,
	const void		       *alpha1,
	const dnnTensorDescriptor_t	aDesc,
	const void		       *A,
	const void		       *alpha2,
	const dnnTensorDescriptor_t	bDesc,
	const void		       *B,
	const void		       *beta,
	const dnnTensorDescriptor_t	cDesc,
	void			       *C);

/*
 *	DNN Filter Descriptor
 */
struct dnnFilterDescriptorStruct
{
    dnnTensorFormat_t format;
    dnnDataType_t dataType;
    //4d filter
    int k;
    int c;
    int h;
    int w;
    //Nd filter
    int nbDims;
    int * filterDimA;
};
typedef struct dnnFilterDescriptorStruct dnnFilterDescriptor;
typedef struct dnnFilterDescriptorStruct * dnnFilterDescriptor_t;

/* Create an instance of FilterStruct */
dnnStatus_t dnnCreateFilterDescriptor(
                    dnnFilterDescriptor_t            *filterDesc );


dnnStatus_t dnnSetFilter4dDescriptor(
                    dnnFilterDescriptor_t             filterDesc,
                    dnnDataType_t                     dataType, /* image data type */
                    dnnTensorFormat_t                 format,
                    int                                 k,        /* number of output feature maps */
                    int                                 c,        /* number of input feature maps */
                    int                                 h,        /* height of each input filter */
                    int                                 w );      /* width of  each input filter */


dnnStatus_t dnnGetFilter4dDescriptor(
                    const dnnFilterDescriptor_t       filterDesc,
                    dnnDataType_t                    *dataType, /* image data type */
                    dnnTensorFormat_t                *format,
                    int                                *k,        /* number of output feature maps */
                    int                                *c,        /* number of input feature maps */
                    int                                *h,        /* height of each input filter */
                    int                                *w );      /* width of  each input filter */


dnnStatus_t dnnSetFilterNdDescriptor(
                    dnnFilterDescriptor_t             filterDesc,
                    dnnDataType_t                     dataType, /* image data type */
                    dnnTensorFormat_t                 format,
                    int                                 nbDims,
                    const int                          *filterDimA );

dnnStatus_t dnnGetFilterNdDescriptor(
                    const dnnFilterDescriptor_t       filterDesc,
                    int                                 nbDimsRequested,
                    dnnDataType_t                    *dataType, /* image data type */
                    dnnTensorFormat_t                *format,
                    int                                *nbDims,
                    int                                *filterDimA );


dnnStatus_t dnnDestroyFilterDescriptor(
                    dnnFilterDescriptor_t             filterDesc );


/*
 *	activation mode
 */
enum dnnActivationModeEnum
{
    DNN_ACTIVATION_SIGMOID    	=   0,
    DNN_ACTIVATION_RELU   		=   1,
    DNN_ACTIVATION_TANH   		=   2,
    DNN_ACTIVATION_CLIPED_RELU    =   3,
    DNN_ACTIVATION_ELU    		=   4,
    DNN_ACTIVATION_GELU		=   5,
    DNN_ACTIVATION_SILU   		=   6,
};
typedef enum dnnActivationModeEnum dnnActivationMode_t;

/*
 *	DNN Activation Descriptor
 */
struct dnnActivationDescriptorStruct
{
    dnnActivationMode_t mode;
    dnnNanPropagation_t    reluNanOpt;
    double coef;
};
typedef struct dnnActivationDescriptorStruct dnnActivationDescriptor;
typedef struct dnnActivationDescriptorStruct * dnnActivationDescriptor_t;

/* Activation functions: All of the form "output = alpha * Op(inputs) + beta * output" */
dnnStatus_t dnnCreateActivationDescriptor(
                    dnnActivationDescriptor_t        *activationDesc);

dnnStatus_t dnnSetActivationDescriptor(
                    dnnActivationDescriptor_t         activationDesc,
                    dnnActivationMode_t               mode,
                    dnnNanPropagation_t               reluNanOpt,
                    double                              coef ); /* ceiling for clipped RELU, alpha for ELU */

dnnStatus_t dnnGetActivationDescriptor(
                    const dnnActivationDescriptor_t   activationDesc,
                    dnnActivationMode_t              *mode,
                    dnnNanPropagation_t              *reluNanOpt,
                    double*                             coef ); /* ceiling for clipped RELU, alpha for ELU */

dnnStatus_t dnnDestroyActivationDescriptor(
                    dnnActivationDescriptor_t activationDesc);

/* Function to perform forward activation  */
dnnStatus_t dnnActivationForward(
                    dnnHandle_t                       handle,
                    dnnActivationDescriptor_t         activationDesc,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y );

/* Function to perform backward activation  */
dnnStatus_t dnnActivationBackward(
                    dnnHandle_t                       handle,
                    dnnActivationDescriptor_t         activationDesc,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       yDesc,
                    const void                         *y,
                    const dnnTensorDescriptor_t       dyDesc,
                    const void                         *dy,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       dxDesc,
                    void                               *dx );
/*
 *	pooling mode
 */
enum dnnPoolingModeEnum
{
    DNN_POOLING_MAX   =   0,
    DNN_POOLING_AVG   =   1,
};
typedef enum dnnPoolingModeEnum dnnPoolingMode_t;

/*
 *	pooling descriptor
 */
struct dnnPoolingDescriptorStruct
{
    int nbDimsRequested;
    dnnPoolingMode_t mode;
    dnnNanPropagation_t maxpoolingNanOpt;
    //params for 2D pooling
    int windowHeight;
    int windowWidth;
    int verticalPadding;
    int horizontalPadding;
    int verticalStride;
    int horizontalStride;
    //params for Nd pooling
    int nbDims;
    int * windowDimA;
    int * paddingA;
    int * strideA;
};
typedef struct dnnPoolingDescriptorStruct dnnPoolingDescriptor;
typedef struct dnnPoolingDescriptorStruct * dnnPoolingDescriptor_t;

/* Create an instance of pooling descriptor */
dnnStatus_t dnnCreatePoolingDescriptor(
                    dnnPoolingDescriptor_t           *poolingDesc );

dnnStatus_t dnnSetPooling2dDescriptor(
                    dnnPoolingDescriptor_t            poolingDesc,
                    dnnPoolingMode_t                  mode,
                    dnnNanPropagation_t               maxpoolingNanOpt,
                    int                                 windowHeight,
                    int                                 windowWidth,
                    int                                 verticalPadding,
                    int                                 horizontalPadding,
                    int                                 verticalStride,
                    int                                 horizontalStride );

dnnStatus_t dnnGetPooling2dDescriptor(
                    const dnnPoolingDescriptor_t      poolingDesc,
                    dnnPoolingMode_t                 *mode,
                    dnnNanPropagation_t              *maxpoolingNanOpt,
                    int                                *windowHeight,
                    int                                *windowWidth,
                    int                                *verticalPadding,
                    int                                *horizontalPadding,
                    int                                *verticalStride,
                    int                                *horizontalStride );

dnnStatus_t dnnSetPoolingNdDescriptor(
                    dnnPoolingDescriptor_t            poolingDesc,
                    const dnnPoolingMode_t            mode,
                    const dnnNanPropagation_t         maxpoolingNanOpt,
                    int                                 nbDims,
                    const int                          *windowDimA,
                    const int                          *paddingA,
                    const int                          *strideA );

dnnStatus_t dnnGetPoolingNdDescriptor(
                    const dnnPoolingDescriptor_t      poolingDesc,
                    int                                 nbDimsRequested,
                    dnnPoolingMode_t                 *mode,
                    dnnNanPropagation_t              *maxpoolingNanOpt,
                    int                                *nbDims,
                    int                                *windowDimA,
                    int                                *paddingA,
                    int                                *strideA );

dnnStatus_t dnnGetPoolingNdForwardOutputDim(
                    const dnnPoolingDescriptor_t      poolingDesc,
                    const dnnTensorDescriptor_t       inputTensorDesc,
                    int                                 nbDims,
                    int                                *outputTensorDimA );

dnnStatus_t dnnGetPooling2dForwardOutputDim(
                    const dnnPoolingDescriptor_t      poolingDesc,
                    const dnnTensorDescriptor_t       inputTensorDesc,
                    int                                *n,
                    int                                *c,
                    int                                *h,
                    int                                *w );

/* Destroy an instance of pooling descriptor */
dnnStatus_t dnnDestroyPoolingDescriptor(
                    dnnPoolingDescriptor_t            poolingDesc );

/* Pooling functions: All of the form "output = alpha * Op(inputs) + beta * output" */

/* Function to perform forward pooling */
dnnStatus_t dnnPoolingForward(
                    dnnHandle_t                       handle,
                    const dnnPoolingDescriptor_t      poolingDesc,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y );

/* Function to perform backward pooling */
dnnStatus_t dnnPoolingBackward(
                    dnnHandle_t                       handle,
                    const dnnPoolingDescriptor_t      poolingDesc,
                    const void                          *alpha,
                    const dnnTensorDescriptor_t       yDesc,
                    const void                         *y,
                    const dnnTensorDescriptor_t       dyDesc,
                    const void                         *dy,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       dxDesc,
                    void                               *dx );


/*
 *	convolution mode
 */
enum dnnConvolutionModeEnum
{
    DNN_CONVOLUTION   =   0,
    DNN_CROSS_CORRELATION =   1,
};
typedef enum dnnConvolutionModeEnum dnnConvolutionMode_t;

/*
 *	convolution forward algo
 */
enum dnnConvolutionFwdAlgoEnum
{
    DNN_CONVOLUTION_FWD_ALGO_IM2COL    =   0,
};
typedef enum dnnConvolutionFwdAlgoEnum dnnConvolutionFwdAlgo_t;

/*
 *	convolution backward filter algo
 */
enum dnnConvolutionBwdFilterAlgoEnum
{
    DNN_CONVOLUTION_BWD_FILTER_ALGO_IM2COL    =   0,
};
typedef enum dnnConvolutionBwdFilterAlgoEnum dnnConvolutionBwdFilterAlgo_t;

/*
 *	convolution backward data algo
 */
enum dnnConvolutionBwdDataAlgoEnum
{
    DNN_CONVOLUTION_BWD_DATA_ALGO_IM2COL  =   0,
};
typedef enum dnnConvolutionBwdDataAlgoEnum dnnConvolutionBwdDataAlgo_t;

/*
 *	DNN Convolution descriptor
 */
struct dnnConvolutionDescriptorStruct
{
    dnnConvolutionMode_t mode;
    dnnDataType_t computeType;
	int groupCount;			//Option for group convolution
    //2D params
    int pad_h;      		//zero-padding height
    int pad_w;     			//zero-padding width
    int u;           		//vertical filter stride
    int v;           		//horizontal filter stride
    int dilation_h;			//filter height dilation
    int dilation_w;			//filter width dilation
    //Nd params
    int arrayLength;    	//Dimension of the convolution
    int * padA;          	//zero-padding size for each dimension
    int * filterStrideA; 	//filter stride for each dimension
    int * dilationA;     	//dilation factor for each dimension
};
typedef struct dnnConvolutionDescriptorStruct dnnConvolutionDescriptor;
typedef struct dnnConvolutionDescriptorStruct * dnnConvolutionDescriptor_t;

/* Create an instance of convolution descriptor */
dnnStatus_t dnnCreateConvolutionDescriptor(
                    dnnConvolutionDescriptor_t       *convDesc );

/* set group convolution param */
dnnStatus_t dnnSetConvolutionGroupCount(
					dnnConvolutionDescriptor_t	   convDesc,
					int									groupCount);

/* get group convolution param */
dnnStatus_t dnnGetConvolutionGroupCount(
					dnnConvolutionDescriptor_t	   convDesc,
					int								   *groupCount);

dnnStatus_t dnnSetConvolution2dDescriptor( dnnConvolutionDescriptor_t convDesc,
                                                 int pad_h,    /* zero-padding height */
                                                 int pad_w,    /* zero-padding width */
                                                 int u,   /* vertical filter stride */
                                                 int v,   /* horizontal filter stride */
                                                 int dilation_h, /* filter dilation in the vertical dimension */
                                                 int dilation_w, /* filter dilation in the horizontal dimension */
                                                 dnnConvolutionMode_t mode,
                                                 dnnDataType_t computeType
                                               );

dnnStatus_t dnnGetConvolution2dDescriptor(  const dnnConvolutionDescriptor_t convDesc,
                                                int* pad_h,    /* zero-padding height */
                                                int* pad_w,    /* zero-padding width */
                                                int* u,        /* vertical filter stride */
                                                int* v,        /* horizontal filter stride */
                                                int* dilation_h, /* filter dilation in the vertical dimension */
                                                int* dilation_w, /* filter dilation in the horizontal dimension */
                                                dnnConvolutionMode_t* mode,
                                                dnnDataType_t *computeType
                                             );

/* Helper function to return the dimensions of the output tensor given a convolution descriptor */
dnnStatus_t dnnGetConvolution2dForwardOutputDim(
                    const dnnConvolutionDescriptor_t  convDesc,
                    const dnnTensorDescriptor_t       inputTensorDesc,
                    const dnnFilterDescriptor_t       filterDesc,
                    int                                *n,
                    int                                *c,
                    int                                *h,
                    int                                *w );

dnnStatus_t dnnSetConvolutionNdDescriptor(
                    dnnConvolutionDescriptor_t        convDesc,
                    int                                 arrayLength,             /* nbDims-2 size */
                    const int                          *padA,
                    const int                          *filterStrideA,
                    const int                          *dilationA,
                    dnnConvolutionMode_t              mode,
                    dnnDataType_t                     computeType );  /* convolution data type */

dnnStatus_t dnnGetConvolutionNdDescriptor(
                    const dnnConvolutionDescriptor_t  convDesc,
                    int                                 arrayLengthRequested,
                    int                                *arrayLength,
                    int                                *padA,
                    int                                *strideA,
                    int                                *dilationA,
                    dnnConvolutionMode_t             *mode,
                    dnnDataType_t                    *computeType );   /* convolution data type */

/* Helper function to return the dimensions of the output tensor given a convolution descriptor */
dnnStatus_t dnnGetConvolutionNdForwardOutputDim(
                    const dnnConvolutionDescriptor_t  convDesc,
                    const dnnTensorDescriptor_t       inputTensorDesc,
                    const dnnFilterDescriptor_t       filterDesc,
                    int                                 nbDims,
                    int                                *tensorOuputDimA );

/* Destroy an instance of convolution descriptor */
dnnStatus_t dnnDestroyConvolutionDescriptor(
                    dnnConvolutionDescriptor_t        convDesc );

/* Convolution functions: All of the form "output = alpha * Op(inputs) + beta * output" */

/* Function to perform the forward pass for batch convolution */
dnnStatus_t dnnConvolutionForward(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnFilterDescriptor_t       wDesc,
                    const void                         *w,
                    const dnnConvolutionDescriptor_t  convDesc,
                    dnnConvolutionFwdAlgo_t           algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y );

dnnStatus_t dnnConvolutionForward_malloc(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnFilterDescriptor_t       wDesc,
                    const void                         *w,
                    const dnnConvolutionDescriptor_t  convDesc,
                    dnnConvolutionFwdAlgo_t           algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y, 
                    void                               *im2col_malloc_ptr,
                    const int64_t                      im2col_malloc_size,
                    void                               *gemm_malloc_ptr,
                    const int64_t                      gemm_malloc_size );


/* Fused conv/bias operation : y = alpha * (conv(x) + bias) + beta * y*/
dnnStatus_t dnnConvolutionBiasForward(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnFilterDescriptor_t       wDesc,
                    const void                         *w,
                    const dnnTensorDescriptor_t       biasDesc,
                    const void                         *bias,

                    const dnnConvolutionDescriptor_t  convDesc,
                    dnnConvolutionFwdAlgo_t           algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y );

dnnStatus_t dnnConvolutionBiasForward_malloc(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnFilterDescriptor_t       wDesc,
                    const void                         *w,
                    const dnnTensorDescriptor_t       biasDesc,
                    const void                         *bias,

                    const dnnConvolutionDescriptor_t  convDesc,
                    dnnConvolutionFwdAlgo_t           algo,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y,
                    void                               *im2col_malloc_ptr,
                    const int64_t                      im2col_malloc_size,
                    void                               *gemm_malloc_ptr,
                    const int64_t                      gemm_malloc_size);

/* Function to compute the bias gradient for batch convolution */
dnnStatus_t dnnConvolutionBackwardBias(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       dyDesc,
                    const void                         *dy,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       dbDesc,
                    void                               *db );

/* Function to compute the filter gradient for batch convolution */
dnnStatus_t dnnConvolutionBackwardFilter(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnTensorDescriptor_t       dyDesc,
                    const void                         *dy,
                    const dnnConvolutionDescriptor_t  convDesc,
                    dnnConvolutionBwdFilterAlgo_t     algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnFilterDescriptor_t       dwDesc,
                    void                               *dw );

dnnStatus_t dnnConvolutionBackwardFilter_malloc(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnTensorDescriptor_t       dyDesc,
                    const void                         *dy,
                    const dnnConvolutionDescriptor_t  convDesc,
                    dnnConvolutionBwdFilterAlgo_t     algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnFilterDescriptor_t       dwDesc,
                    void                               *dw ,
                    void                               *im2col_malloc_ptr,
                    const int64_t                      im2col_malloc_size,
                    void                               *gemm_malloc_ptr,
                    const int64_t                      gemm_malloc_size );




/* Function to compute the data gradient for batch convolution */
dnnStatus_t dnnConvolutionBackwardData(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnFilterDescriptor_t       wDesc,
                    const void                         *w,
                    const dnnTensorDescriptor_t       dyDesc,
                    const void                         *dy,
                    const dnnConvolutionDescriptor_t  convDesc,
                    dnnConvolutionBwdDataAlgo_t       algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       dxDesc,
                    void                               *dx );

dnnStatus_t dnnConvolutionBackwardData_malloc(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnFilterDescriptor_t       wDesc,
                    const void                         *w,
                    const dnnTensorDescriptor_t       dyDesc,
                    const void                         *dy,
                    const dnnConvolutionDescriptor_t  convDesc,
                    dnnConvolutionBwdDataAlgo_t       algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       dxDesc,
                    void                               *dx ,
                    void                               *col2im_malloc_ptr,
                    const int64_t                      col2im_malloc_size,
                    void                               *gemm_malloc_ptr,
                    const int64_t                      gemm_malloc_size );


dnnStatus_t dnnIm2Col(
                    dnnHandle_t                       handle,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnFilterDescriptor_t       wDesc,
                    const dnnConvolutionDescriptor_t  convDesc,
                    void                               *colBuffer );

/*
 *	DNN Deconvolution descriptor
 */
struct dnnDeconvolutionDescriptorStruct
{
    dnnConvolutionMode_t mode;
    dnnDataType_t computeType;
	int groupCount;			//Option for group convolution
    //2D params
    int pad_h;      		//zero-padding height
    int pad_w;     			//zero-padding width
    int u;           		//vertical filter stride
    int v;           		//horizontal filter stride
    int output_pad_h;      		//zero-padding output height
    int output_pad_w;     			//zero-padding output width
    int dilation_h;			//filter height dilation
    int dilation_w;			//filter width dilation
    //Nd params
    int arrayLength;    	//Dimension of the convolution
    int * padA;          	//zero-padding size for each dimension
    int * filterStrideA; 	//filter stride for each dimension
    int * dilationA;     	//dilation factor for each dimension
};
typedef struct dnnDeconvolutionDescriptorStruct dnnDeconvolutionDescriptor;
typedef struct dnnDeconvolutionDescriptorStruct * dnnDeconvolutionDescriptor_t;

/* Create an instance of deconvolution descriptor */
dnnStatus_t dnnCreateDeconvolutionDescriptor(
                    dnnDeconvolutionDescriptor_t       *deconvDesc );

/* set group deconvolution param */
dnnStatus_t dnnSetDeconvolutionGroupCount(
					dnnDeconvolutionDescriptor_t	   deconvDesc,
					int									groupCount);

/* get group deconvolution param */
dnnStatus_t dnnGetDeconvolutionGroupCount(
					dnnDeconvolutionDescriptor_t	   deconvDesc,
					int								   *groupCount);

dnnStatus_t dnnSetDeconvolution2dDescriptor( dnnDeconvolutionDescriptor_t deconvDesc,
                                                 int pad_h,    /* zero-padding height */
                                                 int pad_w,    /* zero-padding width */
                                                 int u,   /* vertical filter stride */
                                                 int v,   /* horizontal filter stride */
                                            	 int output_pad_h,    /*zero-padding output height*/
                                            	 int output_pad_w,    /*zero-padding output width*/
                                                 int dilation_h, /* filter dilation in the vertical dimension */
                                                 int dilation_w, /* filter dilation in the horizontal dimension */
                                                 dnnConvolutionMode_t mode,
                                                 dnnDataType_t computeType
                                               );

dnnStatus_t dnnGetDeconvolution2dDescriptor(  const dnnDeconvolutionDescriptor_t deconvDesc,
                                                int* pad_h,    /* zero-padding height */
                                                int* pad_w,    /* zero-padding width */
                                                int* u,        /* vertical filter stride */
                                                int* v,        /* horizontal filter stride */
                                            	int* output_pad_h,    /*zero-padding output height*/
                                            	int* output_pad_w,    /*zero-padding output width*/
                                                int* dilation_h, /* filter dilation in the vertical dimension */
                                                int* dilation_w, /* filter dilation in the horizontal dimension */
                                                dnnConvolutionMode_t* mode,
                                                dnnDataType_t *computeType
                                             );

/* Helper function to return the dimensions of the output tensor given a deconvolution descriptor */
dnnStatus_t dnnGetDeconvolution2dForwardOutputDim(
                    const dnnDeconvolutionDescriptor_t  deconvDesc,
                    const dnnTensorDescriptor_t       inputTensorDesc,
                    const dnnFilterDescriptor_t       filterDesc,
                    int                                *n,
                    int                                *c,
                    int                                *h,
                    int                                *w );
/* Function to perform the forward pass for batch deconvolution */
dnnStatus_t dnnDeconvolutionForward(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnFilterDescriptor_t       wDesc,
                    const void                         *w,
                    const dnnDeconvolutionDescriptor_t  deconvDesc,
                    dnnConvolutionFwdAlgo_t           algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y );

dnnStatus_t dnnDeconvolutionForward_malloc(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnFilterDescriptor_t       wDesc,
                    const void                         *w,
                    const dnnDeconvolutionDescriptor_t  deconvDesc,
                    dnnConvolutionFwdAlgo_t           algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y,
                    void                               *col2im_malloc_ptr,
                    const int64_t                      col2im_malloc_size,
                    void                               *gemm_malloc_ptr,
                    const int64_t                      gemm_malloc_size);


/* Destroy an instance of deconvolution descriptor */
dnnStatus_t dnnDestroyDeconvolutionDescriptor(
                    dnnDeconvolutionDescriptor_t        deconvDesc );

/* Fused conv/bias operation : y = alpha * (conv(x) + bias) + beta * y*/
dnnStatus_t dnnDeconvolutionBiasForward(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnFilterDescriptor_t       wDesc,
                    const void                         *w,
                    const dnnTensorDescriptor_t       biasDesc,
                    const void                         *bias,

                    const dnnDeconvolutionDescriptor_t  deconvDesc,
                    dnnConvolutionFwdAlgo_t           algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y );

dnnStatus_t dnnDeconvolutionBiasForward_malloc(
                    dnnHandle_t                       handle,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const dnnFilterDescriptor_t       wDesc,
                    const void                         *w,
                    const dnnTensorDescriptor_t       biasDesc,
                    const void                         *bias,

                    const dnnDeconvolutionDescriptor_t  deconvDesc,
                    dnnConvolutionFwdAlgo_t           algo,
                    //void                               *workSpace,
                    //size_t                              workSpaceSizeInBytes,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y,
                    void                               *col2im_malloc_ptr,
                    const int64_t                      col2im_malloc_size,
                    void                               *gemm_malloc_ptr,
                    const int64_t                      gemm_malloc_size);

/*
 *	DNN LRN descriptor
 */
struct dnnLRNDescriptorStruct
{
    int lrnN;
    float lrnAlpha;
    float lrnBeta;
    float lrnK;
};
typedef struct dnnLRNDescriptorStruct dnnLRNDescriptor;
typedef struct dnnLRNDescriptorStruct * dnnLRNDescriptor_t;

/* 
 * Create an instance of LRN (Local Response Normalization) descriptor
 * Uses lrnN=5, lrnAlpha=1e-4, lrnBeta=0.75, lrnK=2.0 as defaults from Krizhevsky'12 ImageNet paper
 */
dnnStatus_t dnnCreateLRNDescriptor(
		    dnnLRNDescriptor_t               *normDesc);

#define DNN_LRN_MIN_N     1       /* minimum allowed lrnN */
#define DNN_LRN_MAX_N     16      /* maximum allowed lrnN */
#define DNN_LRN_MIN_K     1e-5    /* minimum allowed lrnK */
#define DNN_LRN_MIN_BETA  0.01    /* minimum allowed lrnBeta */

/* LRN layer mode */
enum dnnLRNModeEnum
{
    DNN_LRN_CROSS_CHANNEL_DIM1 = 1001, /* Normalize across tensor's dimA[1] dimension */
};
typedef enum dnnLRNModeEnum dnnLRNMode_t;

/*
 * Uses a window [center-lookBehind, center+lookAhead], where
 * lookBehind = (lrnN-1)/2 , lookAhead = lrnN-lookBehind-1.
 */
dnnStatus_t dnnSetLRNDescriptor(
		    dnnLRNDescriptor_t                normDesc,
		    int					lrnN,
		    float				lrnAlpha,
		    float				lrnBeta,
		    float				lrnK);

/*
 * Retrieve the settings currently stored in an LRN layer descriptor
 * Any of the provided pointers can be NULL (no corresponding value will be returned)
 */
dnnStatus_t dnnGetLRNDescriptor(
		    dnnLRNDescriptor_t		normDesc,
		    int				       *lrnN,
		    float			       *lrnAlpha,
		    float			       *lrnBeta,
		    float			       *lrnK);

/* Destroy an instance of LRN descriptor */
dnnStatus_t dnnDestroyLRNDescriptor(
		    dnnLRNDescriptor_t lrnDesc);

/* LRN functions: output = alpha * normalize(x) + beta * old_y */

/* LRN cross-channel forward computation. */
dnnStatus_t dnnLRNCrossChannelForward(
		    dnnHandle_t                       handle, 
		    dnnLRNDescriptor_t                normDesc, 
		    dnnLRNMode_t                      lrnMode, 
		    const void                         *alpha, 
		    const dnnTensorDescriptor_t       xDesc, 
		    const void                         *x, 
		    void			       *scale, 
		    const void                         *beta, 
		    const dnnTensorDescriptor_t       yDesc, 
		    void                               *y);

/* LRN cross-channel backward computation. */
dnnStatus_t dnnLRNCrossChannelBackward(
		    dnnHandle_t                       handle,
                    dnnLRNDescriptor_t                normDesc,
                    dnnLRNMode_t                      lrnMode,
                    const void*                         alpha,
                    const dnnTensorDescriptor_t       yDesc,
                    const void                         *y,
                    const dnnTensorDescriptor_t       dyDesc,
                    const void                         *dy,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
		    const void                         *scale,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       dxDesc,
                    void                               *dx);

/*
 *	softmax algorithm
 */
enum dnnSoftmaxModeEnum
{
    DNN_SOFTMAX_MODE_CHANNEL  =   0, //across C
    DNN_SOFTMAX_MODE_INSTANCE =   1, //across C,H,W
};
typedef enum dnnSoftmaxModeEnum dnnSoftmaxMode_t;

enum dnnSoftmaxAlgorithmEnum
{
    DNN_SOFTMAX_FAST  =   0,  //straightforward softmax
    DNN_SOFTMAX_ACCURATE  =   1,  //scale to avoid potential floating point overflow
    DNN_SOFTMAX_LOG   =   2,  //Log softmax
};
typedef enum dnnSoftmaxAlgorithmEnum dnnSoftmaxAlgorithm_t;

/* Softmax functions: All of the form "output = alpha * Op(inputs) + beta * output" */

/* Function to perform forward softmax */
dnnStatus_t dnnSoftmaxForward(
                    dnnHandle_t                       handle,
                    dnnSoftmaxAlgorithm_t             algo,
                    dnnSoftmaxMode_t                  mode,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y );

/* Function to perform backward softmax */
dnnStatus_t dnnSoftmaxBackward(
                    dnnHandle_t                       handle,
                    dnnSoftmaxAlgorithm_t             algo,
                    dnnSoftmaxMode_t                  mode,
                    const void                         *alpha,
                    const dnnTensorDescriptor_t       yDesc,
                    const void                         *y,
                    const dnnTensorDescriptor_t       dyDesc,
                    const void                         *dy,
                    const void                         *beta,
                    const dnnTensorDescriptor_t       dxDesc,
                    void                               *dx );

/*
 *	BatchNorm algorithm
 */
enum dnnBatchNormModeEnum
{
	/* bnScale, 
 	 * bnBias tensor dims are 1xCxHxWx..
 	 * (one value per CHW...-slice, 
 	 * normalized over N slice) */
    DNN_BATCHNORM_PRE_ACTIVATION  =   0,
	/* bnScale, 
 	 * bnBias tensor dims are 1xCx1x1 
 	 * (one value per C-dim,
 	 * normalized over Nx1xHxW subtensors) */
    DNN_BATCHNORM_SPATIAL =   1,
};
typedef enum dnnBatchNormModeEnum dnnBatchNormMode_t;

#define DNN_BN_MIN_EPSILON 1e-5 /* Minimum epsilon allowed to be used in the Batch Normalization formula */

/*
 * * Performs Batch Normalization during Inference: 
 * * y[i] = bnScale[k]*(x[i]-estimatedMean[k])/sqrt(epsilon+estimatedVariance[k]) + bnBias[k]
 * * with bnScale, bnBias, runningMean, runningInvVariance tensors indexed
 * * according to spatial or per-activation mode. Refer to dnnBatchNormalizationForwardTraining
 * * above for notes on function arguments.
 * */
dnnStatus_t dnnBatchNormalizationForwardInference(
                    dnnHandle_t                       handle,
                    dnnBatchNormMode_t                mode,
                    const void                         *alpha, /* alpha[0] = result blend factor */
                    const void                         *beta,  /* beta[0] = dest layer blend factor */
                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,     /* NxCxHxW */
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y,     /* NxCxHxW */
                    const dnnTensorDescriptor_t       bnScaleBiasMeanVarDesc,
                    const void                         *bnScale,
                    const void                         *bnBias,
                    const void                         *estimatedMean,
                    const void                         *estimatedVariance,
                    double                              epsilon );

/* Computes y = BN(x). Also accumulates moving averages of mean and inverse variances */
dnnStatus_t dnnBatchNormalizationForwardTraining(
                    dnnHandle_t                       handle,
                    dnnBatchNormMode_t                mode,

                    const void                         *alpha, /* alpha[0] = result blend factor */
                    const void                         *beta,  /* beta[0] = dest layer blend factor */

                    const dnnTensorDescriptor_t       xDesc,
                    const void                         *x,     /* NxCxHxW */
                    const dnnTensorDescriptor_t       yDesc,
                    void                               *y,     /* NxCxHxW */

                    /* Shared desc for the next 6 tensors in the argument list.
                       Data type to be set as follows:
                       type = (typeOf(x) == double) ? double : float
                       Dimensions for this descriptor depend on normalization mode
                       - Spatial Normalization : tensors are expected to have dims 1xCx1x1
                        (normalization is performed across NxHxW)
                       - Per-Activation Normalization : tensors are expected to have dims of 1xCxHxW 
                        (normalization is performed across N) */
                    const dnnTensorDescriptor_t       bnScaleBiasMeanVarDesc,

                    /* 'Gamma' and 'Beta' respectively in Ioffe and Szegedy's paper's notation */
                    const void                         *bnScale,
                    const void                         *bnBias,

                    /* MUST use factor=1 in the very first call of a complete training cycle.
                       Use a factor=1/(1+n) at N-th call to the function to get
                       Cumulative Moving Average (CMA) behavior
                       CMA[n] = (x[1]+...+x[n])/n
                       Since CMA[n+1] = (n*CMA[n]+x[n+1])/(n+1) =
                       ((n+1)*CMA[n]-CMA[n])/(n+1) + x[n+1]/(n+1) =
                       CMA[n]*(1-1/(n+1)) + x[n+1]*1/(n+1) */
                    double                              exponentialAverageFactor,

                    /* Used in Training phase only. 
                       runningMean = newMean*factor + runningMean*(1-factor) */
                    void                               *resultRunningMean,
                    /* Output in training mode, input in inference. Is the moving average
                       of  variance[x] (factor is applied in the same way as for runningMean) */
                    void                               *resultRunningVariance,

                    /* Has to be >= CUDNN_BN_MIN_EPSILON. Should be the same in forward and backward functions. */
                    double                              epsilon,

                    /* Optionally save intermediate results from the forward pass here
                       - can be reused to speed up backward pass. NULL if unused */
                    void                               *resultSaveMean,
                    void                               *resultSaveInvVariance );


/* Performs backward pass of Batch Normalization layer. Returns x gradient,
* bnScale gradient and bnBias gradient */
dnnStatus_t dnnBatchNormalizationBackward(
			  	dnnHandle_t                       handle,
			  	dnnBatchNormMode_t                mode,
			  	const void                         *alphaDataDiff,
			  	const void                         *betaDataDiff,
			  	const void                         *alphaParamDiff,
			  	const void                         *betaParamDiff,
			  	const dnnTensorDescriptor_t       xDesc, /* same desc for x, dx, dy */
			  	const void                         *x,
			  	const dnnTensorDescriptor_t       dyDesc,
			  	const void                         *dy,
			  	const dnnTensorDescriptor_t       dxDesc,
			  	void                               *dx,
			  	/* Shared tensor desc for the 4 tensors below */
			  	const dnnTensorDescriptor_t       dBnScaleBiasDesc,
			  	const void                         *bnScale, /* bnBias doesn't affect backpropagation */
			  	/* scale and bias diff are not backpropagated below this layer */
			  	void                               *dBnScaleResult,
			  	void                               *dBnBiasResult,
			  	/* Same epsilon as forward pass */
			  	double                              epsilon,

			  	/* Optionally cached intermediate results from
			  	   forward pass */
			  	const void                         *savedMean,
			  	const void                         *savedInvVariance );

/*
* Derives a tensor descriptor from layer data descriptor for BatchNormalization 
* scale, invVariance, bnBias, bnScale tensors. Use this tensor desc for 
* bnScaleBiasMeanVarDesc and bnScaleBiasDiffDesc in Batch Normalization forward and backward functions.
*/
dnnStatus_t dnnDeriveBNTensorDescriptor(
                    dnnTensorDescriptor_t             derivedBnDesc,
                    const dnnTensorDescriptor_t       xDesc,
                    dnnBatchNormMode_t                mode );

/*
 * Fully connected layer has five APIs
 * 1.dnnFullyConnectedForward
 * 2.dnnFullyConnectedBiasForward
 * 3.dnnFullyConnectedBackwardBias
 * 4.dnnFullyConnectedBackwardFilter
 * 5.dnnFullyConnectedBackwardData
 */
dnnStatus_t dnnFullyConnectedForward(
	dnnHandle_t handle,
	const void *alpha,
	const dnnTensorDescriptor_t xDesc,
	const void *x,
	const dnnFilterDescriptor_t wDesc,
	const void *w,
	const void *beta,
	const dnnTensorDescriptor_t yDesc,
	void *y);

dnnStatus_t dnnFullyConnectedBiasForward(
	dnnHandle_t handle,
	const void *alpha,
	const dnnTensorDescriptor_t xDesc,
	const void *x,
	const dnnFilterDescriptor_t wDesc,
	const void *w,
	const dnnTensorDescriptor_t bDesc,
	const void *bias,
	const void *beta,
	const dnnTensorDescriptor_t yDesc,
	void *y);

dnnStatus_t dnnFullyConnectedBackwardBias(
	dnnHandle_t handle,
	const void *alpha,
	const dnnTensorDescriptor_t dyDesc,
	const void *dy,
	const void *beta,
	const dnnTensorDescriptor_t dbDesc,
	void *db);

dnnStatus_t dnnFullyConnectedBackwardFilter(
	dnnHandle_t handle,
	const void *alpha,
	const dnnTensorDescriptor_t xDesc,
	const void *x,
	const dnnTensorDescriptor_t dyDesc,
	const void *dy,
	const void *beta,
	const dnnFilterDescriptor_t dwDesc,
	void *dw);

dnnStatus_t dnnFullyConnectedBackwardData(
	dnnHandle_t handle,
	const void *alpha,
	const dnnFilterDescriptor_t wDesc,
	const void *w,
	const dnnTensorDescriptor_t dyDesc,
	const void *dy,
	const void *beta,
	const dnnTensorDescriptor_t dxDesc,
	void *dx);









dnnStatus_t cat_f(
                const dnnTensorDescriptor_t       x1Desc,
                void                         *x1,
                const dnnTensorDescriptor_t       x2Desc,
                void                         *x2,
                const dnnTensorDescriptor_t       yDesc,
                void                         *y,
		unsigned int dim );

dnnStatus_t upsample_f(
        const float *k,
        const dnnTensorDescriptor_t inputDesc,
        const void *input,
        const dnnTensorDescriptor_t outputDesc,
        void *output);
//void dnn_init()
//void dnn_halt();

#if defined (__cplusplus)
}
#endif

#endif	/* DNN_H_ */
