#include <iostream>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <kblas.h>
#include <arm_bf16.h>

int main() {

    uint16_t input[16] = {
        0x3f80, 0x3f80, 0x3f80, 0x3f80,
        0x4000, 0x4000, 0x4000, 0x4000,
        0x4040, 0x4040, 0x4040, 0x4040,
        0x4080, 0x4080, 0x4080, 0x4080
    };
    // __bf16 input_bf16[16] = {
    //     1, 1, 1, 1,
    //     2, 2, 2, 2,
    //     3, 3, 3, 3,
    //     4, 4, 4, 4
    // };

    uint16_t weights[16] = {
        0x3f80, 0, 0, 0,
        0, 0x4000, 0, 0,
        0, 0, 0x4040, 0,
        0, 0, 0, 0x4080
    };

    uint16_t output[16];

    __bf16 alpha = vcvth_bf16_f32(1.0f);
    __bf16 beta = vcvth_bf16_f32(0.0f);
    cblas_bgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
        4, 4, 4, alpha,
        reinterpret_cast<const __bf16*>(input), 4,
        reinterpret_cast<const __bf16*>(weights), 4,
        beta,
        reinterpret_cast<__bf16*>(output), 4
    );

    for (int i = 0; i < 15; i++) {
        std::cout << output[i] << std::endl;
    }
    
    return 0;
}