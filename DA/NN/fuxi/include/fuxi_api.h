#ifndef FUXI_API_H
#define FUXI_API_H

#include "fuxi.h"
#include <cstdint>

struct FuxiInitBundle {
    FUXI *model;
    Forcing *forcing;
    stream strm;
    engine *eng;
    Config config;
    memory::data_type dt;
    DataController *data_controller;
    MemoryManager *memory_manager;
    Transformer *decoder;
    memory *mean;
    memory *std;
    memory *channel_mask;
    memory *const_mem;
};

FuxiInitBundle fuxi_init(std::string data_path, std::string precision);
void fuxi_run(FuxiInitBundle &bundle, std::string forecast_time, int iternum, void *received_input, void *sending_output);

#ifdef __cplusplus
extern "C" {
#endif

int32_t fuxi_init_c(const char *data_path, const char *precision);
int32_t fuxi_get_model_info_c(int32_t *in_channels, int32_t *out_channels, int32_t *height, int32_t *width);
int32_t fuxi_run_c(const char *forecast_time, int32_t iternum, void *received_input, void *sending_output);
void fuxi_finalize_c(void);

#ifdef __cplusplus
}
#endif

#endif