#include "fuxi_api.h"
// #include "utils.hpp"
#include <iostream>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <chrono>

using namespace dnnl;

int main() {
    engine eng = engine(engine::kind::cpu, 0);
    stream stream(eng);
    memory::data_type f32 = memory::data_type::f32;
    // memory::desc input_md({1, 200, 400, 1536}, memory::data_type::f32, memory::format_tag::abcd);
    // memory input(input_md, eng);
    // memory output(input_md, eng);
    // memory::desc embed_md({1, 1, 1, 1536}, memory::data_type::f32, memory::format_tag::abcd);
    // memory embed(embed_md, eng);
    // DataController data_controller(eng, "../model/weights/manifest.json", memory::data_type::f32);
    // MemoryManager memory_manager(eng);

    // SwinBlock swin_block("decoder.layers.0", &data_controller, &memory_manager, memory::data_type::f32, input_md, input_md, embed_md, 24, 25, 0);
    // memory_manager.malloc();

    // engine eng = engine(engine::kind::cpu, 0);
    // stream stream(eng);
    // memory::desc input_md({128, 625, 1536}, memory::data_type::f32, memory::format_tag::abc);
    // memory input(input_md, eng);
    // memory output(input_md, eng);
    // memory::desc weights_md({1, 1536, 1536}, memory::data_type::f32, memory::format_tag::abc);
    // memory weights(weights_md, eng);
    // matmul matmul(matmul::primitive_desc(
    //     eng, input_md, weights_md, input_md
    // ));
    // Linear linear("decoder.layers.0.attn.wq", &data_controller, &memory_manager, memory::data_type::f32,
    //     input_md, input_md, false
    // );
    // swin_block.forward(input, output, stream, embed, embed, embed);

    // memory::desc input_md({1, 85, 1801, 3600}, f32, memory::format_tag::abcd);
    // memory input(input_md, eng);
    // memory::desc input_sliced_md = input_md.submemory_desc({1, 85, 1800, 3600}, {0, 0, 0, 0});
    // memory input_sliced(input_sliced_md, eng, input.get_data_handle());
    // memory::desc output_md({1, 1536, 200, 400}, f32, memory::format_tag::abcd);
    // memory output(output_md, eng);
    // memory::desc weights_md({1536, 85, 9, 9}, f32, memory::format_tag::abcd);
    // memory weights(weights_md, eng);
    // memory::desc bias_md({1536}, f32, memory::format_tag::a);
    // memory bias(bias_md, eng);
    // memory::desc conv_input_md({1, 85, 1800, 3600}, f32, memory::format_tag::any);
    // memory::desc conv_weights_md({1536, 85, 9, 9}, f32, memory::format_tag::any);
    // memory::desc conv_output_md({1, 1536, 200, 400}, f32, memory::format_tag::any);
    // memory::desc conv_bias_md({1536}, f32, memory::format_tag::any);
    // convolution_forward::primitive_desc pd(
    //     eng, prop_kind::forward_inference, algorithm::convolution_direct, conv_input_md,
    //     conv_weights_md, conv_bias_md, conv_output_md, {9, 9}, {0, 0}, {0, 0}
    // );
    // convolution_forward conv(pd);
    // // Conv2d conv("decoder.patch_embed.input_proj", &data_controller, &memory_manager, memory::data_type::f32,
    // //     input_md, output_md, 9, 0);
    // load_file_to_memory(input, "../test_output/input.bin");
    // load_file_to_memory(weights, "../model/weights_f32/decoder_patch_embed_input_proj_weight.bin");
    // load_file_to_memory(bias, "../model/weights_f32/decoder_patch_embed_input_proj_bias.bin");
    // memory conv_input(pd.src_desc(), eng);
    // memory conv_weights(pd.weights_desc(), eng);
    // memory conv_output(pd.dst_desc(), eng);
    // memory conv_bias(pd.bias_desc(), eng);
    // reorder(input_sliced, conv_input).execute(stream, input_sliced, conv_input);
    // reorder(weights, conv_weights).execute(stream, weights, conv_weights);
    // reorder(bias, conv_bias).execute(stream, bias, conv_bias);
    // conv.execute(stream, {
    //     {DNNL_ARG_SRC, conv_input}, {DNNL_ARG_WEIGHTS, conv_weights}, {DNNL_ARG_BIAS, conv_bias}, {DNNL_ARG_DST, conv_output}
    // });
    // reorder(conv_output, output).execute(stream, conv_output, output);
    // stream.wait();
    // // memory_manager.malloc();
    // // conv.forward(input, output, stream);
    // output_memory_to_file(output, "../test_output/conv_output.bin");

    memory::desc input_md({128, 640, 1536}, f32, memory::format_tag::abc);
    memory input(input_md, eng);
    memory output(input_md, eng);
    memory::desc weights_md({1, 1536, 1536}, f32, memory::format_tag::acb);
    memory weights(weights_md, eng);
    load_file_to_memory(input, "../test_output/h_0.bin");
    load_file_to_memory(weights, "../model/weights_f32/decoder_layers_0_attn_wq_weight.bin");
    matmul matmul(matmul::primitive_desc(
        eng, input_md, weights_md, input_md
    ));
    matmul.execute(stream, {
        {DNNL_ARG_SRC, input}, {DNNL_ARG_WEIGHTS, weights}, {DNNL_ARG_DST, output}
    });
    stream.wait();
    output_memory_to_file(output, "../test_output/matmul_output.bin");

    return 0;
}