#ifndef DATA_CONTROLLER_H
#define DATA_CONTROLLER_H

#include <dnnl.hpp>
// #include <nlohmann/json.hpp>
#include <string>
#include <unordered_map>
#include <vector>
#include "utils.hpp"
#include "model_weights_config.hpp"

struct DataReorderPack {
    dnnl::memory memory;
    std::unordered_map<int, dnnl::memory> args;
    dnnl::reorder primitive;
    inline void execute(dnnl::stream &stream) {primitive.execute(stream, args);}
};

class DataController {
public:
    DataController(dnnl::engine &eng, const std::string& ckpt_path);
    dnnl::memory get_memory(const std::string& weight_name, memory::data_type dt);
    // DataReorderPack get_reorder_pack_f32(const std::string& weight_name);
    dnnl::engine get_engine() {return eng_;}
    ~DataController();
    
private:
    int hbm_node_id_;
    int ddr_node_id_;
    std::string ckpt_path_;
    // std::unordered_map
    // nlohmann::json meta_;
    // void extract_data_();
    dnnl::engine &eng_;
    std::vector<dnnl::memory> weights_f32_;
    std::vector<dnnl::memory> weights_bf16_;
    static dnnl::memory::format_tag get_format_tag_(int ndim, const std::string &name);

    std::vector<bool> is_loaded_f32_;
    std::vector<bool> is_loaded_bf16_;
    void load_weight_on_demand_(int id, memory::data_type dt);
    
};

#endif