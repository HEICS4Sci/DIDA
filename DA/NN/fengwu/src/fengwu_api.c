/**
 * FengWu 统一 C API（以多步推理语义为基准）
 * 供 main_generic（单步）与 main_multi_step（多步）共用
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "fengwu_api.h"
#include "fengwu_verbose.h"
#include "model.h"
#include "tensor.h"
#include "memory.h"
#include "parallel.h"
#include "arch_config.h"
#include "operators.h"
#if defined(ARCH_X86) || defined(ARCH_920F)
#include <omp.h>
#endif

#if defined(ARCH_SW)
#include "swdnn.h"
#include "layers.h"
#ifdef __sw_64__
#include <athread.h>
#include <crts.h>
#endif

#ifdef __sw_64__
static void SWDNN_INIT(void) {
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
    MemoryAllocator* allocator;
    ThreadPool* thread_pool;
    int initialized;
} FengWuState;

static FengWuState g_state = {NULL, NULL, NULL, 0};

int fengwu_init(const char* config_file, const char* checkpoint_path,
                const char* mean_file, const char* std_file) {
    if (g_state.initialized) {
        fengwu_finalize();
    }

#if defined(ARCH_SW) && defined(__sw_64__)
    FENGWU_LOG("Initializing CRTS runtime system...\n");
    CRTS_init();
    FENGWU_LOG("Initializing SWDNN library...\n");
    SWDNN_INIT();
    FENGWU_LOG("CRTS/SWDNN initialized\n\n");
#endif

    FENGWU_LOG("Initializing memory allocator and thread pool...\n");

    /* 从环境变量读取 MPI rank，使本进程数据分配在与计算核同一 NUMA（rank % numa_nodes） */
    int mpi_rank = 0;
    const char* rank_env = getenv("OMPI_COMM_WORLD_RANK");
    if (!rank_env) rank_env = getenv("PMI_RANK");
    if (!rank_env) rank_env = getenv("MPI_LOCALRANKID");
    if (rank_env) mpi_rank = atoi(rank_env);
    if (mpi_rank < 0) mpi_rank = 0;

    int my_numa_node = 0;
#if defined(ARCH_X86)
    int numa_nodes = 8;
    my_numa_node = mpi_rank % numa_nodes;
    size_t ddr_per_numa = 32ULL * 1024 * 1024 * 1024;
    MemoryConfig mem_config = {
        .ddr_pool_size = numa_nodes * ddr_per_numa,
        .hbm_pool_size = 0,
        .numa_nodes = numa_nodes
    };
    int max_th = omp_get_max_threads();
    if (max_th <= 0) max_th = 8;
    ParallelConfig par_config = {
        .num_threads = max_th,
        .num_numa_nodes = numa_nodes,
        .threads_per_numa = (max_th >= numa_nodes) ? (max_th / numa_nodes) : 1,
        .enable_nested = 0
    };
#elif defined(ARCH_920F)
    int numa_nodes = 16;
    my_numa_node = mpi_rank % numa_nodes;
    MemoryConfig mem_config = {
        .ddr_pool_size = 64ULL * 1024 * 1024 * 1024,
        .hbm_pool_size = 0,
        .numa_nodes = numa_nodes
    };
    ParallelConfig par_config = {
        .num_threads = omp_get_max_threads(),
        .num_numa_nodes = numa_nodes,
        .threads_per_numa = omp_get_max_threads(),
        .enable_nested = 0
    };
#else
    MemoryConfig mem_config = {
        .ddr_pool_size = 16 * 1024 * 1024 * 1024UL,
        .hbm_pool_size = 0,
        .numa_nodes = 1
    };
    ParallelConfig par_config = {
        .num_threads = 8,
        .num_numa_nodes = 1,
        .threads_per_numa = 8,
        .enable_nested = 0
    };
#endif

    g_state.allocator = memory_allocator_create(&mem_config);
    if (!g_state.allocator) {
        fprintf(stderr, "ERROR: Failed to create memory allocator\n");
        return -1;
    }
    g_state.thread_pool = thread_pool_create(&par_config);
    if (!g_state.thread_pool) {
        fprintf(stderr, "ERROR: Failed to create thread pool\n");
        memory_allocator_destroy(g_state.allocator);
        g_state.allocator = NULL;
        return -1;
    }

#if defined(USE_ONEDNN)
    op_onednn_warmup_matmul();
    op_onednn_warmup_conv();
    op_onednn_warmup_activation();
    op_onednn_warmup_layernorm();
#endif

    FENGWU_LOG("Creating model from config...\n");
    g_state.model = model_create(config_file, g_state.allocator, g_state.thread_pool, my_numa_node);
    if (!g_state.model) {
        fprintf(stderr, "ERROR: Failed to create model\n");
        thread_pool_destroy(g_state.thread_pool);
        memory_allocator_destroy(g_state.allocator);
        g_state.thread_pool = NULL;
        g_state.allocator = NULL;
        return -1;
    }

    FENGWU_LOG("Loading model weights...\n");
    if (model_load_weights(g_state.model, checkpoint_path) != 0) {
        fprintf(stderr, "ERROR: Failed to load weights\n");
        model_destroy(g_state.model);
        thread_pool_destroy(g_state.thread_pool);
        memory_allocator_destroy(g_state.allocator);
        g_state.model = NULL;
        g_state.thread_pool = NULL;
        g_state.allocator = NULL;
        return -1;
    }

    FENGWU_LOG("Loading normalization parameters...\n");
    if (mean_file && std_file) {
        if (model_load_normalization(g_state.model, mean_file, std_file) != 0) {
            fprintf(stderr, "ERROR: Failed to load normalization parameters\n");
            model_destroy(g_state.model);
            thread_pool_destroy(g_state.thread_pool);
            memory_allocator_destroy(g_state.allocator);
            g_state.model = NULL;
            g_state.thread_pool = NULL;
            g_state.allocator = NULL;
            return -1;
        }
    } else {
        for (int i = 0; i < g_state.model->in_channels; i++) {
            g_state.model->mean[i] = 0.0f;
            g_state.model->std[i] = 1.0f;
        }
    }

    g_state.initialized = 1;
    FENGWU_LOG("FengWu initialized successfully\n");
    FENGWU_LOG("  Image size: [%d, %d]\n", g_state.model->img_size[0], g_state.model->img_size[1]);
    FENGWU_LOG("  Input channels: %d, Output channels: %d\n", g_state.model->in_channels, g_state.model->out_channels);
    FENGWU_LOG("  NUMA node (data): %d (MPI rank %% numa_nodes)\n\n", g_state.model->numa_node);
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
        fprintf(stderr, "ERROR: FengWu not initialized. Call fengwu_init() first.\n");
        return -1;
    }
    if (!input || !output || !input->data || !output->data) {
        fprintf(stderr, "ERROR: input or output tensor is NULL or has NULL data\n");
        return -1;
    }
    if (input->shape[1] != g_state.model->in_channels) {
        fprintf(stderr, "ERROR: Input channels mismatch: got %ld, expected %d\n",
                (long)input->shape[1], g_state.model->in_channels);
        return -1;
    }
    if (output->shape[1] != g_state.model->out_channels) {
        fprintf(stderr, "ERROR: Output channels mismatch: got %ld, expected %d\n",
                (long)output->shape[1], g_state.model->out_channels);
        return -1;
    }
    if (input->shape[2] != g_state.model->img_size[0] || input->shape[3] != g_state.model->img_size[1] ||
        output->shape[2] != g_state.model->img_size[0] || output->shape[3] != g_state.model->img_size[1]) {
        fprintf(stderr, "ERROR: Image size mismatch\n");
        return -1;
    }
    return run_forward(input, output);
}

int fengwu_run_ptrs(const float* input_data, float* output_buffer,
                    int batch_size, int in_channels, int height, int width) {
    if (!g_state.initialized || !g_state.model) {
        fprintf(stderr, "ERROR: FengWu not initialized. Call fengwu_init() first.\n");
        return -1;
    }
    if (!input_data || !output_buffer) {
        fprintf(stderr, "ERROR: input_data or output_buffer is NULL\n");
        return -1;
    }
    if (in_channels != g_state.model->in_channels) {
        fprintf(stderr, "ERROR: Input channels mismatch: got %d, expected %d\n",
                in_channels, g_state.model->in_channels);
        return -1;
    }
    if (height != g_state.model->img_size[0] || width != g_state.model->img_size[1]) {
        fprintf(stderr, "ERROR: Image size mismatch: got [%d, %d], expected [%d, %d]\n",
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
        fprintf(stderr, "ERROR: Failed to create tensor views\n");
        return -1;
    }
    int ret = run_forward(input_view, output_view);
    tensor_destroy(input_view);
    tensor_destroy(output_view);
    return ret;
}

int fengwu_apply_input_normalization(float* data, int in_channels, int height, int width) {
    if (!g_state.initialized || !g_state.model) {
        fprintf(stderr, "ERROR: FengWu not initialized\n");
        return -1;
    }
    if (in_channels != g_state.model->in_channels ||
        height != g_state.model->img_size[0] || width != g_state.model->img_size[1]) {
        fprintf(stderr, "ERROR: Shape mismatch for normalization\n");
        return -1;
    }
    const float* mean = g_state.model->mean;
    const float* std = g_state.model->std;
    int64_t spatial = (int64_t)height * width;
    for (int c = 0; c < in_channels; c++) {
        float m = mean[c];
        float s = std[c];
        if (s == 0.0f) s = 1.0f;
        for (int64_t i = 0; i < spatial; i++)
            data[c * spatial + i] = (data[c * spatial + i] - m) / s;
    }
    return 0;
}

int fengwu_apply_output_denormalization(float* data, int out_channels, int height, int width) {
    if (!g_state.initialized || !g_state.model) {
        fprintf(stderr, "ERROR: FengWu not initialized\n");
        return -1;
    }
    int max_ch = g_state.model->in_channels; /* mean/std length */
    if (out_channels <= 0 || out_channels > max_ch ||
        height != g_state.model->img_size[0] || width != g_state.model->img_size[1]) {
        fprintf(stderr, "ERROR: Invalid shape for output denormalization (out_channels=%d max=%d)\n",
                out_channels, max_ch);
        return -1;
    }
    const float* mean = g_state.model->mean;
    const float* std = g_state.model->std;
    int64_t spatial = (int64_t)height * width;
    for (int c = 0; c < out_channels; c++) {
        float m = mean[c];
        float s = std[c];
        if (s == 0.0f) s = 1.0f;
        for (int64_t i = 0; i < spatial; i++)
            data[c * spatial + i] = data[c * spatial + i] * s + m;
    }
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
    FENGWU_LOG("Cleaning up FengWu resources...\n");
    if (g_state.model) {
        model_destroy(g_state.model);
        g_state.model = NULL;
    }
    if (g_state.allocator) {
        memory_allocator_destroy(g_state.allocator);
        g_state.allocator = NULL;
    }
    if (g_state.thread_pool) {
        thread_pool_destroy(g_state.thread_pool);
        g_state.thread_pool = NULL;
    }

#if defined(ARCH_SW) && defined(__sw_64__)
    FENGWU_LOG("Shutting down athread environment...\n");
    athread_halt();
    FENGWU_LOG("Athread halted\n");
#endif

    g_state.initialized = 0;
    FENGWU_LOG("FengWu finalized\n");
}
