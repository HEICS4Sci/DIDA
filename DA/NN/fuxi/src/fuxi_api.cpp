#include "fuxi_api.h"
#include <numa.h>

FuxiInitBundle fuxi_init(std::string data_path, std::string precision) {
    int cpu = sched_getcpu();
    int node = numa_node_of_cpu(cpu);
    std::string model_path = data_path + "/" + std::to_string(node) + "/model";
    data_path = data_path + "/" + std::to_string(node) + "/data";
    std::string mean_path = data_path + "/fp32_mean.bin";
    std::string std_path = data_path + "/fp32_std.bin";
    std::string channel_mask_path = data_path + "/fp32_channel_mask.bin";
    std::string const_path = data_path + "/" + precision + "_const.bin";
    std::string forcing_path = data_path + "/" + precision + "_forcing.bin";
    Config config(model_path, mean_path, std_path, channel_mask_path, const_path, forcing_path, precision);
    // std::cout << "Data path: " << config.get_data_path() << std::endl;
    std::cout << "Checkpoint path: " << config.get_ckpt_path() << std::endl;

    dnnl::engine *eng;
    if (config.get_device() == "cpu") { 
        eng = new engine(dnnl::engine::kind::cpu, 0);
    } else {
        throw std::runtime_error("Unsupported device type!");
    }

    DataController *data_controller = new DataController(*eng, config.get_ckpt_path(), memory::data_type::f32);
    MemoryManager *memory_manager = new MemoryManager(*eng);
    std::cout << "DataController initialized successful!" << std::endl;

    auto stream = dnnl::stream(*eng);

    memory::data_type dt;
    if (config.get_precision() == "bf16") {
        dt = memory::data_type::bf16;
    } else if (config.get_precision() == "fp32") {
        dt = memory::data_type::f32;
    } else {
        throw std::runtime_error("Unsupported data type!");
    }

    std::cout << "Running on precision: " << config.get_precision() << std::endl;

    std::vector<int> image_size = config.get_image_size();
    int upper_chans = config.get_upper_chans();
    int lower_chans = config.get_lower_chans();
    int const_chans = config.get_const_chans();
    int hidden_dim = config.get_hidden_dim();
    int window_size = config.get_window_size();
    int patch_size = config.get_patch_size();
    std::vector<int> depths = config.get_depths();
    int num_heads = config.get_num_heads();
    std::string frame_interval = config.get_frame_interval();
    std::vector<int> forecast_steps = config.get_forecast_steps();
    memory::desc input_md(
        {1, upper_chans + lower_chans, image_size[0], image_size[1]}, dt, memory::format_tag::abcd
    );
    memory::desc output_md(
        {1, upper_chans + lower_chans, image_size[0], image_size[1]}, dt, memory::format_tag::abcd
    );
    memory::desc timestep_md(
        {1, 1}, dt, memory::format_tag::ab
    );
    memory::desc const_md(
        {1, const_chans, image_size[0], image_size[1]}, dt, memory::format_tag::abcd
    );

    std::cout << "Initializing decoder..." << std::endl;

    Transformer *decoder = new Transformer("decoder", data_controller, memory_manager, dt,
        input_md, output_md, {{"const", const_md}, {"step", timestep_md}, {"hour", timestep_md}, {"doy", timestep_md}},
        1, 1, hidden_dim, upper_chans, image_size, window_size, patch_size, depths, num_heads
    );

    std::unordered_map<std::string, std::vector<std::string>> indix_map = {
        {"logid", {"tp"}},
        {"zeroid", {
        "u100m", "v100m", "ws100m", 
        "lcc", "mcc", "hcc", "tcc",
        "ssr", "ssrd", "fdir", "ttr", "tp"}     
        }
    };
    std::unordered_map<std::string, std::vector<int>> indices = {};

    std::unordered_map<std::string, int> fuxi_to_idx;
    for (int i = 0; i < FUXI_CHANNEL.size(); i++) {
        fuxi_to_idx[FUXI_CHANNEL[i]] = i;
    }
    for (auto it1 = indix_map.begin(); it1 != indix_map.end(); it1++) {
        auto tag = it1->first;
        auto list = it1->second;
        indices[tag] = {};
        for (auto it2 = list.begin(); it2 != list.end(); it2++) {
            auto channel = *it2;
            indices[tag].push_back(fuxi_to_idx[channel]);
        }
    }

    std::cout << "Loading buffers..." << std::endl;

    // auto mean_path = config.get_mean_path();
    // auto std_path = config.get_std_path();
    // auto channel_mask_path = config.get_channel_mask_path();
    // auto const_path = config.get_const_path();

    memory::desc mean_std_md({1, upper_chans + lower_chans, 1, 1}, memory::data_type::f32, memory::format_tag::abcd);
    memory *mean = new memory(mean_std_md, *eng);
    memory *std = new memory(mean_std_md, *eng);
    memory::desc channel_mask_md({1, upper_chans + lower_chans, image_size[0], image_size[1]}, memory::data_type::u8, memory::format_tag::abcd);
    // memory::desc const_md({1, const_chans, image_size[0], image_size[1]}, dt, memory::format_tag::abcd);
    memory *channel_mask = new memory(channel_mask_md, *eng);
    memory *const_mem = new memory(const_md, *eng);
    load_file_to_memory(*mean, mean_path);
    load_file_to_memory(*std, std_path);
    load_file_to_memory(*channel_mask, channel_mask_path);
    load_file_to_memory(*const_mem, const_path);

    #ifdef FUXI_VERBOSE
    std::cout << "Got mean!" << std::endl;
    print_stats(*mean, *eng, stream);
    output_memory_to_file(*mean, "mean.bin");
    std::cout << "Got std!" << std::endl;
    print_stats(*std, *eng, stream);
    output_memory_to_file(*std, "std.bin");
    std::cout << "Got channel_mask!" << std::endl;
    print_stats(*channel_mask, *eng, stream);
    output_memory_to_file(*channel_mask, "channel_mask.bin");
    std::cout << "Got const!" << std::endl;
    print_stats(*const_mem, *eng, stream);
    output_memory_to_file(*const_mem, "const.bin");
    #endif

    std::unordered_map<std::string, memory*> buffers = {
        {"mean", mean}, {"std", std}, {"channel_mask", channel_mask}, {"const", const_mem}
    };

    std::cout << "Initializing FUXI..." << std::endl;
    FUXI *model = new FUXI(data_controller, memory_manager, dt, input_md, decoder, frame_interval, forecast_steps, indices, buffers);

    // auto forcing_path = config.get_forcing_path();
    Forcing *forcing = new Forcing(*eng, forcing_path, dt);

    #ifdef FUXI_VERBOSE
    std::cout << "Got forcing!" << std::endl;
    print_stats(forcing->forcing_data, *eng, stream);
    output_memory_to_file(forcing->forcing_data, "forcing.bin");
    #endif

    memory::desc received_input_md({1, (int)DIDA_CHANNEL.size(), image_size[0], image_size[1]}, dt, memory::format_tag::abcd);
    memory_manager->notice(10, received_input_md, MemoryTier::HBM);
    memory::desc input_gen_md({1, (int)FUXI_CHANNEL.size(), image_size[0], image_size[1]}, dt, memory::format_tag::abcd);
    memory_manager->notice(11, input_gen_md);

    memory_manager->malloc();

    return {model, forcing, stream, eng, config, dt};
}

void fuxi_run(FuxiInitBundle &bundle, std::string forecast_time, int iternum, void *received_input, void *sending_output) {
    FUXI *model = bundle.model;
    Forcing *forcing = bundle.forcing;
    stream stream = bundle.strm;
    engine *eng = bundle.eng;
    Config config = bundle.config;
    memory::data_type dt = bundle.dt;
    std::vector<int> image_size = config.get_image_size();
    int upper_chans = config.get_upper_chans();
    int lower_chans = config.get_lower_chans();
    int const_chans = config.get_const_chans();
    int hidden_dim = config.get_hidden_dim();
    // std::string forecast_time = config.get_forecast_time();

    memory::desc received_input_md({1, (int)DIDA_CHANNEL.size(), image_size[0], image_size[1]}, dt, memory::format_tag::abcd);
    // memory::desc received_input_nchw_md({1, (int)DIDA_CHANNEL.size(), image_size[0], image_size[1]}, dt, memory::format_tag::abcd);
    memory received_input_view = model->get_memory_manager()->get_memory(10, received_input_md);
    write_to_dnnl_memory(received_input, received_input_view);
    // memory received_input_nchw(received_input_nchw_md, eng);
    // reorder(received_input_view, received_input_nchw).execute(stream, received_input_view, received_input_nchw);
    
    #ifdef FUXI_VERBOSE
    stream.wait();
    std::cout << "Got received_input!" << std::endl;
    print_stats(received_input_view, *eng, stream);
    // output_memory_to_file(received_input_view, "received_input.bin");
    #endif

    memory::desc input_gen_md({1, (int)FUXI_CHANNEL.size(), image_size[0], image_size[1]}, dt, memory::format_tag::abcd);
    memory input_gen = model->get_memory_manager()->get_memory(11, input_gen_md);

    generate_input(*eng, stream, received_input_view, input_gen, *forcing, dt);
    std::cout << "Input generated!" << std::endl;

    #ifdef FUXI_VERBOSE
    print_stats(input_gen, *eng, stream);
    output_memory_to_file(input_gen, "input_gen_" + std::to_string(iternum) + ".bin");
    #endif

    // memory::desc input_5D_md({1, 1, (int)FUXI_CHANNEL.size(), image_size[0], image_size[1]}, dt, memory::format_tag::abcde);
    // memory input_5D(input_5D_md, eng, input_gen.get_data_handle());

    model->predict(input_gen, stream, {forecast_time}, iternum);
    std::cout << "Model predict finished!" << std::endl;

    #ifdef FUXI_VERBOSE
    output_memory_to_file(input_gen, "final_result_" + std::to_string(iternum) + ".bin");
    #endif

    memory output_gen = model->get_memory_manager()->get_memory(10, received_input_md);
    degenerate_output(*eng, stream, input_gen, output_gen, *forcing,dt);
    std::cout << "Output degenerated!" << std::endl;

    #ifdef FUXI_VERBOSE
    print_stats(output_gen, *eng, stream);
    output_memory_to_file(output_gen, "output_gen_" + std::to_string(iternum) + ".bin");
    #endif

    // memory sending_output_view(received_input_md, *eng);
    // reorder(output_gen, sending_output_view).execute(stream, output_gen, sending_output_view);
    // stream.wait();
    read_from_dnnl_memory(sending_output, output_gen);
}