#ifndef CONFIG_H
#define CONFIG_H

#include <string>
#include <vector>
// #include <nlohmann/json.hpp>

class Config {
public:
    Config(std::string ckpt_path, std::string mean_path, std::string std_path, std::string channel_mask_path, std::string const_path, std::string forcing_path, std::string precision)
        : ckpt_path_(ckpt_path), mean_path_(mean_path), std_path_(std_path), channel_mask_path_(channel_mask_path), const_path_(const_path), forcing_path_(forcing_path), precision_(precision) {}

    // std::string const get_data_path() {return data_path_;}
    std::string const get_ckpt_path() {return ckpt_path_;}
    std::string const get_mean_path() {return mean_path_;}
    std::string const get_std_path() {return std_path_;}
    std::string const get_channel_mask_path() {return channel_mask_path_;}
    std::string const get_const_path() {return const_path_;}
    std::string const get_forcing_path() {return forcing_path_;}
    // std::string const get_input_path() {return config_["input_path"];}
    std::string const get_device() {return "cpu";}
    std::string const get_precision() {return precision_;}
    // std::string const get_forecast_time() {return config_["forecast_time"];}
    std::vector<int> const get_forecast_steps() {return {1};}
    int const get_patch_size() {return 9;}
    int const get_window_size() {return 25;}
    std::vector<int> const get_image_size() {return {1801, 3600};}
    int const get_const_chans() {return 6;}
    int const get_upper_chans() {return 65;}    
    int const get_lower_chans() {return 20;}
    std::string const get_frame_interval() {return "6h";}
    int const get_in_frames() {return 1;}
    int const get_out_frames() {return 1;}
    int const get_hidden_dim() {return 1536;}
    int const get_num_heads() {return 24;}
    std::vector<int> const get_depths() {return {5, 5, 5, 5, 5, 5};}
private:
    // nlohmann::json config_;
    // std::string data_path_;
    std::string ckpt_path_;
    std::string mean_path_;
    std::string std_path_;
    std::string channel_mask_path_;
    std::string const_path_;
    std::string forcing_path_;
    std::string precision_;
};

#endif