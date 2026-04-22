#ifndef MODULE_BASE_H
#define MODULE_BASE_H

#include <kblas.h>
#include <kdnn.hpp>
#include <dnnl.hpp>
#include <arm_bf16.h>
#include "consts.h"
#include "data_controller.h"
#include "memory_manager.h"
#include "utils.hpp"
#include "perftest.h"

using namespace dnnl;

class ModuleBase {
public:
    virtual ~ModuleBase() = default;

    ModuleBase(std::string name, DataController *dc, MemoryManager *mm, dnnl::memory::data_type dtype) : 
        name_(name), dc_(dc), mm_(mm), dtype_(dtype) {}
    virtual void forward(dnnl::memory& input, dnnl::memory& output, 
                                 dnnl::stream& stream) {}
    
    // virtual dnnl::memory::desc get_expected_input_desc() const = 0;
    
    // virtual dnnl::memory::desc get_output_desc() const = 0;
    virtual void set_name(std::string name) {name_ = name;}
    virtual std::string name() const {return name_;}

protected:
    std::string name_;
    DataController *dc_;
    MemoryManager *mm_;
    dnnl::memory::data_type dtype_;
};

#endif