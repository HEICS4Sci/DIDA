/**
 * FengWu 统一 C API（以多步推理语义为基准）
 * 供 main_generic（单步）与 main_multi_step（多步）共用
 */

#define _GNU_SOURCE  /* for sched_getcpu() on Linux */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "fengwu_api.h"
#include "model.h"
#include "tensor.h"
#include "arch_config.h"
#include "operators.h"
#include "fengwu_log.h"
#include "memtrack.h"
#include "fengwu_mem.h"
#if defined(ARCH_X86) || defined(ARCH_920F)
#include <omp.h>
#endif

#if defined(ARCH_920F) || defined(ARCH_X86)
#include <sched.h>
#include <numa.h>
#endif

#if defined(ARCH_SW)
#include "../../c_model/include/swdnn.h"
#include "../../c_model/include/layers.h"
#ifdef __sw_64__
#include <athread.h>
#include <crts.h>
#endif

#ifdef __sw_64__
void SWDNN_INIT(void) {
    format = SWDNN_TENSOR_NCHW;
    mode = SWDNN_CONVOLUTION;
    dataType = SWDNN_DATA_FLOAT;
    algo = SWDNN_CONVOLUTION_FWD_ALGO_IM2COL;
    maxpoolingNanOpt = SWDNN_PROPAGATE_NAN;
    pooling_mode = SWDNN_POOLING_MAX;
    swdnnCreate(&handle);
    swdnnCreateTensorDescriptor(&xDesc);
    swdnnCreateTensorDescriptor(&yDesc);
    swdnnCreateTensorDescriptor(&bDesc);
    swdnnCreateFilterDescriptor(&wDesc);
    swdnnCreateConvolutionDescriptor(&convDesc);
    swdnnSetConvolutionGroupCount(convDesc, Group);
    bnmode = SWDNN_BATCHNORM_SPATIAL;
    alpha = 1.0;
    beta = 0.0;
    epsilon = 1e-5;
    ExponentialAverageFactor = 0.1;
    swdnnCreateTensorDescriptor(&bnScaleBiasMeanVarDesc);
    swdnnCreatePoolingDescriptor(&poolingDesc);
}
#endif
#endif

typedef struct {
    FengWuModel* model;
    int initialized;
} FengWuState;

static FengWuState g_state = {NULL, 0};

int fengwu_detect_numa_node(void) {
    int cpu = sched_getcpu();
    if (cpu >= 0) {
        int node = numa_node_of_cpu(cpu);
        if (node >= 0) {
            fengwu_printf("Detected NUMA node %d (CPU %d)\n", node, cpu);
            return node;
        }
    }
    fengwu_printf("WARNING: Failed to detect NUMA node, defaulting to 0\n");
    return 0;
}

int fengwu_init(const char* config_file, const char* checkpoint_path,
                const char* mean_file, const char* std_file) {
    if (g_state.initialized) {
        fengwu_finalize();
    }

    memtrack_init();

    int numa_node = fengwu_detect_numa_node();

    /* 初始化内存池：预分配8GB，后续所有 malloc/calloc 从池中取 */
    if (fengwu_mem_init(0, numa_node) != 0) {
        fengwu_eprintf("ERROR: Failed to initialize memory pool\n");
        return -1;
    }

#if defined(ARCH_SW) && defined(__sw_64__)
    fengwu_printf("Initializing CRTS runtime system...\n");
    CRTS_init();
    fengwu_printf("Initializing SWDNN library...\n");
    SWDNN_INIT();
    fengwu_printf("CRTS/SWDNN initialized\n\n");
#endif

#if defined(USE_ONEDNN)
    op_onednn_warmup_matmul();
    op_onednn_warmup_conv();
    op_onednn_warmup_activation();
    op_onednn_warmup_layernorm();
#endif

    fengwu_printf("Creating model from config...\n");
    g_state.model = model_create(config_file, numa_node);
    if (!g_state.model) {
        fengwu_eprintf( "ERROR: Failed to create model\n");
        return -1;
    }

    fengwu_printf("Loading model weights...\n");
    if (model_load_weights(g_state.model, checkpoint_path) != 0) {
        fengwu_eprintf( "ERROR: Failed to load weights\n");
        model_destroy(g_state.model);
        g_state.model = NULL;
        return -1;
    }

    fengwu_printf("Loading normalization parameters...\n");
    if (mean_file && std_file) {
        if (model_load_normalization(g_state.model, mean_file, std_file) != 0) {
            fengwu_eprintf( "ERROR: Failed to load normalization parameters\n");
            model_destroy(g_state.model);
            g_state.model = NULL;
            return -1;
        }
    } else {
        for (int i = 0; i < g_state.model->in_channels; i++) {
            g_state.model->mean[i] = 0.0f;
            g_state.model->std[i] = 1.0f;
        }
    }

    g_state.initialized = 1;
    fengwu_printf("FengWu initialized successfully\n");
    fengwu_printf("  Image size: [%d, %d]\n", g_state.model->img_size[0], g_state.model->img_size[1]);
    fengwu_printf("  Input channels: %d, Output channels: %d\n\n", g_state.model->in_channels, g_state.model->out_channels);
    return 0;
}

static int run_forward(Tensor* input, Tensor* output) {
    if (input->ndim != 4 || output->ndim != 4) return -1;
    if (input->shape[1] != g_state.model->in_channels) return -1;
    if (output->shape[1] != g_state.model->out_channels) return -1;
    if (input->shape[2] != g_state.model->img_size[0] || input->shape[3] != g_state.model->img_size[1]) return -1;
    if (output->shape[2] != g_state.model->img_size[0] || output->shape[3] != g_state.model->img_size[1]) return -1;
    model_forward(g_state.model, input, output);
    return 0;
}

int fengwu_run(Tensor* input, Tensor* output) {
    if (!g_state.initialized || !g_state.model) {
        fengwu_eprintf( "ERROR: FengWu not initialized. Call fengwu_init() first.\n");
        return -1;
    }
    if (!input || !output || !input->data || !output->data) {
        fengwu_eprintf( "ERROR: input or output tensor is NULL or has NULL data\n");
        return -1;
    }
    if (input->shape[1] != g_state.model->in_channels) {
        fengwu_eprintf( "ERROR: Input channels mismatch: got %ld, expected %d\n",
                (long)input->shape[1], g_state.model->in_channels);
        return -1;
    }
    if (output->shape[1] != g_state.model->out_channels) {
        fengwu_eprintf( "ERROR: Output channels mismatch: got %ld, expected %d\n",
                (long)output->shape[1], g_state.model->out_channels);
        return -1;
    }
    if (input->shape[2] != g_state.model->img_size[0] || input->shape[3] != g_state.model->img_size[1] ||
        output->shape[2] != g_state.model->img_size[0] || output->shape[3] != g_state.model->img_size[1]) {
        fengwu_eprintf( "ERROR: Image size mismatch\n");
        return -1;
    }
    return run_forward(input, output);
}

int fengwu_run_ptrs(const float* input_data, float* output_buffer,
                    int batch_size, int in_channels, int height, int width) {
    if (!g_state.initialized || !g_state.model) {
        fengwu_eprintf( "ERROR: FengWu not initialized. Call fengwu_init() first.\n");
        return -1;
    }
    if (!input_data || !output_buffer) {
        fengwu_eprintf( "ERROR: input_data or output_buffer is NULL\n");
        return -1;
    }
    if (in_channels != g_state.model->in_channels) {
        fengwu_eprintf( "ERROR: Input channels mismatch: got %d, expected %d\n",
                in_channels, g_state.model->in_channels);
        return -1;
    }
    if (height != g_state.model->img_size[0] || width != g_state.model->img_size[1]) {
        fengwu_eprintf( "ERROR: Image size mismatch: got [%d, %d], expected [%d, %d]\n",
                height, width, g_state.model->img_size[0], g_state.model->img_size[1]);
        return -1;
    }

    int64_t input_shape[] = {batch_size, in_channels, height, width};
    int64_t output_shape[] = {batch_size, g_state.model->out_channels, height, width};
    Tensor* input_view = tensor_create_view(input_shape, 4, DTYPE_FP32, (void*)input_data);
    Tensor* output_view = tensor_create_view(output_shape, 4, DTYPE_FP32, (void*)output_buffer);
    if (!input_view || !output_view) {
        if (input_view) tensor_destroy(input_view);
        if (output_view) tensor_destroy(output_view);
        fengwu_eprintf( "ERROR: Failed to create tensor views\n");
        return -1;
    }
    int ret = run_forward(input_view, output_view);
    tensor_destroy(input_view);
    tensor_destroy(output_view);
    return ret;
}

int fengwu_apply_input_normalization(float* data, int in_channels, int height, int width) {
    if (!g_state.initialized || !g_state.model) {
        fengwu_eprintf("ERROR: FengWu not initialized (initialized=%d, model=%p)\n",
                       g_state.initialized, (void*)g_state.model);
        return -1;
    }
    FengWuModel* m = g_state.model;
    // Sanity check: detect corrupted model struct
    if (m->in_channels <= 0 || m->in_channels > 10000 ||
        m->img_size[0] <= 0 || m->img_size[0] > 100000 ||
        m->img_size[1] <= 0 || m->img_size[1] > 100000) {
        fengwu_eprintf("ERROR: Model struct appears corrupted! "
                       "in_channels=%d, img_size=[%d, %d], model ptr=%p\n",
                       m->in_channels, m->img_size[0], m->img_size[1], (void*)m);
        return -1;
    }
    if (in_channels != m->in_channels ||
        height != m->img_size[0] || width != m->img_size[1]) {
        fengwu_eprintf("ERROR: Shape mismatch for input normalization: "
                       "got (%d, %d, %d), expected (%d, %d, %d)\n",
                       in_channels, height, width,
                       m->in_channels, m->img_size[0], m->img_size[1]);
        return -1;
    }
    const float* mean = g_state.model->mean;
    const float* std = g_state.model->std;
    int64_t spatial = (int64_t)height * width;
    
#if defined(ARCH_X86) || defined(ARCH_920F)
    // OpenMP 并行化：每个 channel 独立处理
    #pragma omp parallel for schedule(static)
    for (int c = 0; c < in_channels; c++) {
        float m = mean[c];
        float s = std[c];
        if (s == 0.0f) s = 1.0f;
        float* channel_data = data + c * spatial;
        // 内层循环向量化
        for (int64_t i = 0; i < spatial; i++) {
            channel_data[i] = (channel_data[i] - m) / s;
        }
    }
#else
    // 非 OpenMP 平台：保持原有串行实现
    for (int c = 0; c < in_channels; c++) {
        float m = mean[c];
        float s = std[c];
        if (s == 0.0f) s = 1.0f;
        for (int64_t i = 0; i < spatial; i++)
            data[c * spatial + i] = (data[c * spatial + i] - m) / s;
    }
#endif
    return 0;
}

int fengwu_apply_output_denormalization(float* data, int out_channels, int height, int width) {
    if (!g_state.initialized || !g_state.model) {
        fengwu_eprintf("ERROR: FengWu not initialized\n");
        return -1;
    }
    if (height != g_state.model->img_size[0] || width != g_state.model->img_size[1]) {
        fengwu_eprintf("ERROR: Shape mismatch for output denormalization: "
                       "got (out_ch=%d, %d, %d), expected (*, %d, %d)\n",
                       out_channels, height, width,
                       g_state.model->img_size[0], g_state.model->img_size[1]);
        return -1;
    }
    const float* mean = g_state.model->mean;
    const float* std = g_state.model->std;
    int n_mean_std = g_state.model->in_channels;
    int64_t spatial = (int64_t)height * width;
    
#if defined(ARCH_X86) || defined(ARCH_920F)
    // OpenMP 并行化：每个 channel 独立处理
    #pragma omp parallel for schedule(static)
    for (int c = 0; c < out_channels; c++) {
        float m = mean[c % n_mean_std];
        float s = std[c % n_mean_std];
        if (s == 0.0f) s = 1.0f;
        float* channel_data = data + c * spatial;
        // 内层循环向量化
        for (int64_t i = 0; i < spatial; i++) {
            channel_data[i] = channel_data[i] * s + m;
        }
    }
#else
    // 非 OpenMP 平台：保持原有串行实现
    for (int c = 0; c < out_channels; c++) {
        float m = mean[c % n_mean_std];
        float s = std[c % n_mean_std];
        if (s == 0.0f) s = 1.0f;
        for (int64_t i = 0; i < spatial; i++)
            data[c * spatial + i] = data[c * spatial + i] * s + m;
    }
#endif
    return 0;
}

int fengwu_get_model_info(int* in_channels, int* out_channels, int* height, int* width) {
    if (!g_state.initialized || !g_state.model) {
        return -1;
    }
    if (in_channels) *in_channels = g_state.model->in_channels;
    if (out_channels) *out_channels = g_state.model->out_channels;
    if (height) *height = g_state.model->img_size[0];
    if (width) *width = g_state.model->img_size[1];
    return 0;
}

void fengwu_finalize(void) {
    if (!g_state.initialized) {
        return;
    }

    /* 在释放模型之前打印内存追踪报告 */
    memtrack_print_report();

    fengwu_printf("Cleaning up FengWu resources...\n");
    if (g_state.model) {
        model_destroy(g_state.model);
        g_state.model = NULL;
    }

#if defined(ARCH_SW) && defined(__sw_64__)
    fengwu_printf("Shutting down athread environment...\n");
    athread_halt();
    fengwu_printf("Athread halted\n");
#endif

    memtrack_cleanup();

    /* 销毁内存池（释放预分配的大块内存） */
    fengwu_mem_destroy();

    g_state.initialized = 0;
    fengwu_printf("FengWu finalized\n");
}
