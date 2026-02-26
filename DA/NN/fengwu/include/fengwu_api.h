#ifndef FENGWU_API_H
#define FENGWU_API_H

#include <stddef.h>
#include "tensor.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =============================================================================
 * FengWu 推理 API（单步/多步统一）
 * 主代码提前 alloc input/output Tensor，通过 fengwu_run 传入，无内部 alloc/copy。
 * ============================================================================= */

/**
 * FengWu 初始化（单步/多步语义统一）
 * 创建 allocator、thread_pool、模型、权重、归一化参数。
 * 若已初始化则先 finalize 再初始化。
 *
 * @param config_file     模型配置文件路径
 * @param checkpoint_path 权重文件路径
 * @param mean_file       归一化 mean 文件路径（可为 NULL）
 * @param std_file        归一化 std 文件路径（可为 NULL）
 * @return 0 成功，非 0 失败
 */
int fengwu_init(const char* config_file, const char* checkpoint_path,
                const char* mean_file, const char* std_file);

/**
 * FengWu 单步推理（传入 Tensor，无内部 alloc/copy）
 * 调用方提前分配 input/output Tensor，第一步前对 input 做归一化（可调 fengwu_apply_input_normalization）。
 *
 * @param input  输入 Tensor [batch, in_channels, height, width]，数据需已就绪（已归一化或上一步输出前 in_ch 通道）
 * @param output 输出 Tensor [batch, out_channels, height, width]，由调用方预分配
 * @return 0 成功，非 0 失败
 */
int fengwu_run(Tensor* input, Tensor* output);

/**
 * FengWu 单步推理（传入裸指针，供 Fortran 等通过 iso_c_binding 调用；内部用 view 无大块 alloc/copy）
 */
int fengwu_run_ptrs(const float* input_data, float* output_buffer,
                    int batch_size, int in_channels, int height, int width);

/**
 * 对给定缓冲区做输入归一化（使用已加载的 mean/std）
 * 单步推理或多步第一步前调用一次即可。
 *
 * @param data        待归一化的 float 缓冲区
 * @param in_channels 通道数
 * @param height      高
 * @param width       宽
 * @return 0 成功，非 0 失败
 */
int fengwu_apply_input_normalization(float* data, int in_channels, int height, int width);

/**
 * 对给定缓冲区做输出反归一化（output_phys = output_norm * std + mean）
 * 与 Python 端 denormalization 一致，推理后调用，保证返回 DA 的是物理量。
 *
 * @param data           模型输出的 float 缓冲区（就地修改）
 * @param out_channels   要反归一化的通道数（如 69，使用 mean/std 前 out_channels 个）
 * @param height         高
 * @param width          宽
 * @return 0 成功，非 0 失败
 */
int fengwu_apply_output_denormalization(float* data, int out_channels, int height, int width);

/**
 * 获取模型维度，用于分配输出或解析 shape。
 *
 * @param in_channels  输出：输入通道数（可传 NULL）
 * @param out_channels 输出：输出通道数（可传 NULL）
 * @param height       输出：高（可传 NULL）
 * @param width        输出：宽（可传 NULL）
 * @return 0 成功，非 0 未初始化
 */
int fengwu_get_model_info(int* in_channels, int* out_channels, int* height, int* width);

/**
 * FengWu 清理，释放所有资源。
 */
void fengwu_finalize(void);

#ifdef __cplusplus
}
#endif

#endif /* FENGWU_API_H */
