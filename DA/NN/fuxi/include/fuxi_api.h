#ifndef FUXI_API_H
#define FUXI_API_H

#include "fuxi.h"

struct FuxiInitBundle {
    FUXI *model;
    Forcing *forcing;
    stream strm;
    engine *eng;
    Config config;
    memory::data_type dt;
};

FuxiInitBundle fuxi_init(std::string data_path, std::string precision);
void fuxi_run(FuxiInitBundle &bundle, std::string forecast_time, int iternum, void *received_input, void *sending_output);

#endif