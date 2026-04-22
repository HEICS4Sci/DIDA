#ifndef FLASH_ATTENTION_H
#define FLASH_ATTENTION_H

#include <oneapi/dnnl/dnnl.hpp>
#include <cmath>
using namespace dnnl;
#include <limits>

void flash_attention_onednn(engine& eng, stream& s,
                            memory& Q, memory& K, memory& V,
                            memory& O, float dropout_p = 0.0f);

#endif