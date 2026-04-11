#ifndef FUXI_H
#define FUXI_H

// #include <dnnl.h>
// #include <string>
// #include <cstdio>

#include "config.h"
#include "data_controller.h"
// #include "utils.hpp"
#include "module_base.h"
#include "models.h"
#include "memory_manager.h"
#include <chrono>
// #include "blocked_attention.h"

class FUXI {
public:
    FUXI(DataController *dc, MemoryManager *mm, memory::data_type dtype, memory::desc inout_md, Transformer *decoder, std::string frame_interval, std::vector<int> forecast_steps,
        std::unordered_map<std::string, std::vector<int>> &indices, std::unordered_map<std::string, memory*> &buffers);
    
    // in-place
    void predict(memory &input, stream &stream, std::vector<std::string> times, int step);
    MemoryManager *get_memory_manager() {return mm_;}

private:
    DataController *dc_;
    MemoryManager *mm_;
    memory::data_type dtype_;
    Transformer *decoder_;
    std::unordered_map<std::string, memory> conds_;
    std::chrono::seconds frame_interval_;
    std::vector<int> forecast_steps_;
    int max_forcast_steps_;
    std::unordered_map<std::string, std::vector<int>> indices_;
    memory *mean_;
    memory *std_;
    memory *const_;
    memory *channel_mask_;

    memory::desc inout_md_;

    // Time format: 20240606T00
    void get_conds(std::vector<std::string> times, int step);
    // 5D, ntchw
    void normalize(memory &input, stream &stream);
    // 4D, nchw
    void unnormalize(memory &input, stream &stream);
    // 5D, ntchw
    void reset_input(memory &input, stream &stream);

    // Normalize
    eltwise_forward clamp_1_;
    eltwise_forward add_1_;
    eltwise_forward log_;
    eltwise_forward clamp_2_;
    binary minus_mean_;
    binary div_std_;
    memory::desc one_channel_md_;
    
    // Unnormalize
    binary mul_std_;
    binary add_mean_;
    eltwise_forward min_1_;
    eltwise_forward exp_;

    // Reset input
    binary scaling_channel_mask_;
    eltwise_forward reset_;

    // For sst copy
    reorder one_channel_copy_;
};

extern const std::vector<std::string> FUXI_CHANNEL;
extern const std::vector<std::string> DIDA_CHANNEL;

struct Forcing {
    memory forcing_data;
    std::vector<std::string> forcing_var;
    std::vector<bool> rollout;
    int num_lat;
    int num_lon;
    memory::data_type dt;
    Forcing(engine &eng, std::string forcing_path, memory::data_type dtype, std::vector<std::string> var = {"sst", "tcw"}, std::vector<bool> rout = {false, true}, int nlat = 1801, int nlon = 3600);
};

void generate_input(engine &eng, stream &stream, memory &input, memory &inpt_gen, Forcing &forcing, memory::data_type dt, int num_lat = 1801, int num_lon = 3600);

// Overwrite the forcing argument
void degenerate_output(engine &eng, stream &stream, memory &output, memory &opt_gen, Forcing &forcing, memory::data_type dt, int num_lat = 1801, int num_lon = 3600);

#endif