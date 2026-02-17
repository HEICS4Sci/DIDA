# FengWu inference library for DIDA NN coupler.
# Built as subproject from DA/utils; DIDA_PLATFORM is set by parent (x86, kp, sw).
cmake_minimum_required(VERSION 3.10)
project(fengwu C)

set(CMAKE_C_STANDARD 11)

# Verbose logging: -DFENGWU_VERBOSE=ON or add_compile_definitions(FENGWU_VERBOSE)
option(FENGWU_VERBOSE "Enable FengWu verbose (stdout) logging" OFF)
if(FENGWU_VERBOSE)
  add_compile_definitions(FENGWU_VERBOSE)
  message(STATUS "FengWu: verbose logging enabled")
endif()

# Map DIDA platform to FengWu architecture
if(DIDA_PLATFORM STREQUAL "sw")
  set(FENGWU_ARCH "SW")
  set(IS_ARM FALSE)
else()
  # x86 and kp both use oneDNN
  set(FENGWU_ARCH "X86")
  set(IS_ARM FALSE)
endif()
message(STATUS "FengWu: DIDA_PLATFORM=${DIDA_PLATFORM} -> FENGWU_ARCH=${FENGWU_ARCH}")

# Architecture definitions
if(FENGWU_ARCH STREQUAL "SW")
  add_compile_definitions(ARCH_SW USE_SWDNN USE_SWBLAS)
  message(STATUS "FengWu: Sunway (swdnn/swblas)")
else()
  add_compile_definitions(ARCH_X86 USE_ONEDNN)
  message(STATUS "FengWu: x86/kp (oneDNN)")
endif()

# Include dirs
set(FENGWU_ROOT ${CMAKE_CURRENT_SOURCE_DIR})

# ===================== Source files =====================
set(CORE_SOURCES
  src/core/tensor.c
  src/core/memory.c
  src/core/parallel.c
)

set(OPERATOR_SOURCES
  src/operators/activation.c
  src/operators/layernorm.c
  src/operators/window_attention.c
  src/operators/matmul.c
  src/operators/conv.c
)

set(MODEL_SOURCES
  src/model/model.c
  src/model/swin_block.c
)

# ===================== SW: Athread and extra sources =====================
if(FENGWU_ARCH STREQUAL "SW")
  set(SWDNN_ROOT ${FENGWU_ROOT}/../c_model-sw)
  set(SWDNN_INCLUDE ${SWDNN_ROOT}/include)
  set(SWDNN_LIBS_DIR ${SWDNN_ROOT}/libs)
  if(EXISTS "${SWDNN_ROOT}/include")
    message(STATUS "FengWu SW: using c_model-sw at ${SWDNN_ROOT}")
  endif()
  add_compile_definitions(__sw_64__ USE_ATHREAD)
  list(APPEND CORE_SOURCES
    src/core/athread_spawn.c
    src/core/athread_hash.c
    src/core/athread_system.c
  )
  set(BASE_C_FLAGS "-w -mieee -O3 -ffast-math -funroll-loops -ftree-vectorize -fcommon -fPIC")
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${BASE_C_FLAGS}")
  # Athread slave object
  set(SLAVE_C_FLAGS "-mslave" "-w" "-mieee" "-fPIC")
  set(SLAVE_OPT "-O3" "-msimd" "-faddress_align=64")
  add_custom_command(
    OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/athread_slave.o
    COMMAND ${CMAKE_C_COMPILER} ${SLAVE_C_FLAGS} ${SLAVE_OPT} -D__sw_slave__
            -I${FENGWU_ROOT}/include
            -c ${FENGWU_ROOT}/src/core/athread_slave.c
            -o ${CMAKE_CURRENT_BINARY_DIR}/athread_slave.o
    DEPENDS ${FENGWU_ROOT}/src/core/athread_slave.c ${FENGWU_ROOT}/include/athread_utils.h
    COMMENT "FengWu: compiling Athread slave"
    VERBATIM
  )
  add_custom_target(athread_slave_obj ALL DEPENDS ${CMAKE_CURRENT_BINARY_DIR}/athread_slave.o)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -mhybrid -z muldefs -fPIC")
endif()

# ===================== Libraries: core, operators, model, api =====================
add_library(fengwu_core STATIC ${CORE_SOURCES})
target_include_directories(fengwu_core PRIVATE ${FENGWU_ROOT}/include)
if(FENGWU_ARCH STREQUAL "SW")
  target_include_directories(fengwu_core PRIVATE ${SWDNN_INCLUDE})
  target_compile_options(fengwu_core PRIVATE -mhost)
  target_link_libraries(fengwu_core PUBLIC m)
  if(TARGET athread_slave_obj)
    add_dependencies(fengwu_core athread_slave_obj)
    set_target_properties(fengwu_core PROPERTIES STATIC_LIBRARY_FLAGS "${CMAKE_CURRENT_BINARY_DIR}/athread_slave.o")
  endif()
else()
  find_package(OpenMP REQUIRED)
  target_link_libraries(fengwu_core PUBLIC OpenMP::OpenMP_C m pthread)
  # NUMA: support NUMA_ROOT (same as fengwu_inference/scripts/x86_build.sh)
  set(NUMA_ROOT "" CACHE PATH "NUMA install prefix")
  find_path(NUMA_INCLUDE_DIR
    NAMES numa.h
    HINTS ${NUMA_ROOT}/include /usr/include
  )
  find_library(NUMA_LIBRARY
    NAMES numa
    HINTS ${NUMA_ROOT}/lib ${NUMA_ROOT}/lib64 /usr/lib /usr/lib64 /usr/lib/x86_64-linux-gnu /usr/lib/aarch64-linux-gnu
  )
  if(NUMA_INCLUDE_DIR AND NUMA_LIBRARY)
    target_include_directories(fengwu_core PRIVATE ${NUMA_INCLUDE_DIR})
    target_link_libraries(fengwu_core PUBLIC ${NUMA_LIBRARY})
    message(STATUS "FengWu: Found NUMA ${NUMA_LIBRARY}")
  else()
    message(FATAL_ERROR "NUMA required for x86/kp (numa.h). Set NUMA_ROOT, e.g. -DNUMA_ROOT=/path/to/numactl or install libnuma-dev.")
  endif()
endif()

add_library(fengwu_operators STATIC ${OPERATOR_SOURCES})
target_include_directories(fengwu_operators PRIVATE ${FENGWU_ROOT}/include)
target_link_libraries(fengwu_operators PUBLIC fengwu_core)
if(FENGWU_ARCH STREQUAL "SW")
  target_include_directories(fengwu_operators PRIVATE ${SWDNN_INCLUDE})
  target_compile_options(fengwu_operators PRIVATE -mhost)
  target_link_libraries(fengwu_operators PUBLIC swdnn swblas2)
  if(TARGET athread_slave_obj)
    add_dependencies(fengwu_operators athread_slave_obj)
  endif()
else()
  set(DNNL_ROOT "" CACHE PATH "oneDNN install prefix")
  if(NOT DNNL_ROOT OR NOT EXISTS "${DNNL_ROOT}/lib")
    set(DNNL_ROOT "/usr/local")
  endif()
  set(DNNL_LIB_DIR "lib")
  if(NOT TARGET dnnl)
    add_library(dnnl SHARED IMPORTED)
    set_target_properties(dnnl PROPERTIES
      IMPORTED_LOCATION "${DNNL_ROOT}/${DNNL_LIB_DIR}/libdnnl.so"
      INTERFACE_INCLUDE_DIRECTORIES "${DNNL_ROOT}/include"
    )
  endif()
  target_link_libraries(fengwu_operators PUBLIC OpenMP::OpenMP_C m dnnl)
  target_include_directories(fengwu_operators PRIVATE ${DNNL_ROOT}/include)
endif()

add_library(fengwu_model STATIC ${MODEL_SOURCES})
target_include_directories(fengwu_model PRIVATE ${FENGWU_ROOT}/include)
target_link_libraries(fengwu_model PUBLIC fengwu_operators fengwu_core)
if(FENGWU_ARCH STREQUAL "SW")
  target_compile_options(fengwu_model PRIVATE -mhost)
endif()

add_library(fengwu_api STATIC src/fengwu_api.c)
target_include_directories(fengwu_api PUBLIC ${FENGWU_ROOT}/include)
target_link_libraries(fengwu_api PUBLIC fengwu_model)
if(FENGWU_ARCH STREQUAL "SW")
  target_include_directories(fengwu_api PRIVATE ${SWDNN_INCLUDE})
  target_compile_options(fengwu_api PRIVATE -mhost)
  if(TARGET athread_slave_obj)
    add_dependencies(fengwu_api athread_slave_obj)
  endif()
  target_link_libraries(fengwu_api PUBLIC swdnn swblas2 m_slave pthread gfortran m)
  link_directories(${SWDNN_LIBS_DIR})
else()
  find_package(OpenMP REQUIRED)
  target_link_libraries(fengwu_api PUBLIC fengwu_model OpenMP::OpenMP_C m dnnl)
  if(NUMA_LIBRARY)
    target_link_libraries(fengwu_api PUBLIC ${NUMA_LIBRARY})
  endif()
endif()
