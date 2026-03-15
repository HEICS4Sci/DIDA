# FengWu inference library for DIDA NN coupler.
# Built as subproject from DA/utils; DIDA_PLATFORM is set by parent (x86, kp, sw).
# Adapted from fengwu_inference-pxy: arch 920F/X86/SW, MTO/EXO/CONVO/OGELU/ELO/EPO options.
cmake_minimum_required(VERSION 3.10)
project(fengwu C)

set(CMAKE_C_STANDARD 11)

# Map DIDA platform to FengWu architecture (pxy: 920F, X86, SW)
if(DIDA_PLATFORM STREQUAL "sw")
  set(FENGWU_ARCH "SW")
  set(IS_ARM FALSE)
elseif(DIDA_PLATFORM STREQUAL "kp")
  set(FENGWU_ARCH "920F")
  set(IS_ARM TRUE)
else()
  set(FENGWU_ARCH "X86")
  set(IS_ARM FALSE)
endif()
message(STATUS "FengWu: DIDA_PLATFORM=${DIDA_PLATFORM} -> FENGWU_ARCH=${FENGWU_ARCH}")

# Architecture compile definitions (与 fengwu_inference-C2 一致：USE_ONEDNN 由 option 控制)
if(FENGWU_ARCH STREQUAL "SW")
  add_compile_definitions(ARCH_SW USE_SWDNN USE_SWBLAS)
  message(STATUS "FengWu: Sunway (swdnn/swblas)")
elseif(FENGWU_ARCH STREQUAL "920F")
  add_compile_definitions(ARCH_920F)
  message(STATUS "FengWu: 920F/kp")
else()
  add_compile_definitions(ARCH_X86)
  message(STATUS "FengWu: x86")
endif()

option(USE_ONEDNN "Enable oneDNN backend for 920F/X86" OFF)
if(USE_ONEDNN)
  add_compile_definitions(USE_ONEDNN)
  message(STATUS "FengWu: oneDNN backend ENABLED")
else()
  message(STATUS "FengWu: oneDNN backend DISABLED (using CBLAS/scalar fallbacks)")
endif()

# ===================== Optimization options (pxy defaults for X86/920F) =====================
set(_OPT_DEFAULT OFF)
if(FENGWU_ARCH STREQUAL "X86" OR FENGWU_ARCH STREQUAL "920F")
  set(_OPT_DEFAULT ON)
endif()
option(MTO1 "QKV projection sgemm (920F/X86)" ${_OPT_DEFAULT})
option(MTO2 "Q@K^T sgemm (920F/X86)" ${_OPT_DEFAULT})
option(MTO3 "attn@V sgemm (920F/X86)" ${_OPT_DEFAULT})
option(MTO4 "proj sgemm (920F/X86)" ${_OPT_DEFAULT})
option(EXO  "KSVML SVE expf in softmax (920F)" ${_OPT_DEFAULT})
option(OGELU "bias-then-GELU in op_linear_gelu" ${_OPT_DEFAULT})
option(CONVO "op_conv_transpose2d in decoder" ${_OPT_DEFAULT})
option(ELO   "op_layer_norm in encoder final norm" ${_OPT_DEFAULT})
option(EPO   "sgemm_ for encoder projection" ${_OPT_DEFAULT})
option(FENGWU_VERBOSE "fengwu_printf/fengwu_eprintf output" OFF)

if(FENGWU_VERBOSE)
  add_compile_definitions(FENGWU_VERBOSE=1)
else()
  add_compile_definitions(FENGWU_VERBOSE=0)
endif()
if(MTO1)
  add_compile_definitions(MTO1)
endif()
if(MTO2)
  add_compile_definitions(MTO2)
endif()
if(MTO3)
  add_compile_definitions(MTO3)
endif()
if(MTO4)
  add_compile_definitions(MTO4)
endif()
if(EXO)
  add_compile_definitions(EXO)
endif()
if(OGELU)
  add_compile_definitions(OGELU)
endif()
if(CONVO)
  add_compile_definitions(CONVO)
endif()
if(ELO)
  add_compile_definitions(ELO)
endif()
if(EPO)
  add_compile_definitions(EPO)
endif()

set(FENGWU_ROOT ${CMAKE_CURRENT_SOURCE_DIR})

# ===================== Source files (pxy + DIDA memory/parallel) =====================
set(CORE_SOURCES
  src/core/tensor.c
  src/core/timing.c
  src/core/memtrack.c
  src/core/fengwu_mem.c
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

# ===================== SW: Athread and c_model-sw =====================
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
  set(BASE_C_FLAGS "-w -mieee -g -O3 -ffast-math -funroll-loops -ftree-vectorize -fcommon -fPIC")
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${BASE_C_FLAGS}")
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

# ===================== X86/920F: OpenMP, NUMA, oneDNN, CBLAS, KSVML =====================
# 依赖发现逻辑与 fengwu_inference-C2/CMakeLists.txt 保持一致
if(FENGWU_ARCH STREQUAL "X86" OR FENGWU_ARCH STREQUAL "920F")
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -g -O3 -fopenmp -ffast-math -Wall -funroll-loops -ftree-vectorize")
  if(ENABLE_ASAN)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fsanitize=address -fno-omit-frame-pointer")
    message(STATUS "FengWu: AddressSanitizer enabled")
  endif()
  if(IS_ARM)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -march=armv8.2-a+fp16+dotprod+sve")
  else()
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -march=native -mtune=native")
  endif()

  find_package(OpenMP REQUIRED COMPONENTS C)

  # NUMA: -DNUMA_ROOT > ENV{NUMA_ROOT} > 系统路径；搜索含 ${NUMA_ROOT} 本身
  if(DEFINED ENV{NUMA_ROOT} AND NOT NUMA_ROOT)
    set(NUMA_ROOT "$ENV{NUMA_ROOT}" CACHE PATH "NUMA install prefix (from env)")
  endif()
  find_path(NUMA_INCLUDE_DIR NAMES numa.h
    HINTS ${NUMA_ROOT}/include PATHS /usr/include)
  find_library(NUMA_LIBRARY NAMES numa
    HINTS ${NUMA_ROOT}/lib ${NUMA_ROOT}/lib64 ${NUMA_ROOT}
    PATHS /usr/lib /usr/lib64 /usr/lib/x86_64-linux-gnu /usr/lib/aarch64-linux-gnu)
  if(NUMA_INCLUDE_DIR AND NUMA_LIBRARY)
    message(STATUS "FengWu: NUMA ${NUMA_LIBRARY}")
    include_directories(${NUMA_INCLUDE_DIR})
  else()
    message(WARNING "FengWu: NUMA not found, using malloc fallback")
  endif()

  # CBLAS: -DCBLAS_LIBRARY > ENV{CBLAS_LIBRARY} > 自动搜索（含 kblas）
  if(DEFINED ENV{CBLAS_LIBRARY} AND NOT CBLAS_LIBRARY)
    set(CBLAS_LIBRARY "$ENV{CBLAS_LIBRARY}" CACHE FILEPATH "CBLAS library (from env)")
  endif()
  if(CBLAS_LIBRARY)
    message(STATUS "FengWu: CBLAS ${CBLAS_LIBRARY}")
  else()
    set(_CBLAS_HINTS)
    if(FENGWU_ARCH STREQUAL "X86" AND DEFINED ENV{MKLROOT})
      list(APPEND _CBLAS_HINTS $ENV{MKLROOT}/lib $ENV{MKLROOT}/lib/intel64)
    endif()
    if(DEFINED ENV{LIBRARY_PATH})
      string(REPLACE ":" ";" _lib_path_list "$ENV{LIBRARY_PATH}")
      list(APPEND _CBLAS_HINTS ${_lib_path_list})
    endif()
    if(DEFINED DNNL_ROOT)
      list(APPEND _CBLAS_HINTS ${DNNL_ROOT}/lib ${DNNL_ROOT}/lib64)
    endif()
    list(APPEND _CBLAS_HINTS /usr/lib /usr/lib/x86_64-linux-gnu /usr/lib/aarch64-linux-gnu /usr/local/lib /usr/local/lib64)
    find_library(CBLAS_LIBRARY NAMES kblas mkl_rt openblas cblas blas HINTS ${_CBLAS_HINTS})
    if(CBLAS_LIBRARY)
      message(STATUS "FengWu: CBLAS ${CBLAS_LIBRARY}")
    else()
      message(WARNING "FengWu: CBLAS not found; window_attention may fail at link.")
    endif()
  endif()

  # KML 数学库（920F）: libkm（标量）、libksvml（SVE 向量）
  if(FENGWU_ARCH STREQUAL "920F")
    set(_KML_HINTS)
    if(DEFINED ENV{LIBRARY_PATH})
      string(REPLACE ":" ";" _kml_lib_path "$ENV{LIBRARY_PATH}")
      list(APPEND _KML_HINTS ${_kml_lib_path})
    endif()
    if(DEFINED ENV{KMLROOT})
      list(APPEND _KML_HINTS $ENV{KMLROOT}/lib)
    endif()
    find_library(KM_LIBRARY NAMES km HINTS ${_KML_HINTS})
    if(KM_LIBRARY)
      message(STATUS "FengWu: KM ${KM_LIBRARY}")
    endif()

    if(DEFINED ENV{KSVML_LIBRARY} AND NOT KSVML_LIBRARY)
      set(KSVML_LIBRARY "$ENV{KSVML_LIBRARY}" CACHE FILEPATH "KSVML library (from env)")
    endif()
    if(KSVML_LIBRARY)
      message(STATUS "FengWu: KSVML ${KSVML_LIBRARY}")
    else()
      set(_KSVML_HINTS ${_KML_HINTS})
      if(DEFINED KSVML_ROOT AND NOT "${KSVML_ROOT}" STREQUAL "")
        list(INSERT _KSVML_HINTS 0 ${KSVML_ROOT})
      endif()
      find_library(KSVML_LIBRARY NAMES ksvml HINTS ${_KSVML_HINTS})
      if(KSVML_LIBRARY)
        message(STATUS "FengWu: KSVML ${KSVML_LIBRARY}")
      else()
        message(STATUS "FengWu: KSVML not found. SVE vectorized expf will not be available.")
      endif()
    endif()
  endif()

  # oneDNN（仅 USE_ONEDNN=ON 时创建 imported target）
  if(USE_ONEDNN)
    if(NOT DEFINED DNNL_ROOT OR "${DNNL_ROOT}" STREQUAL "")
      message(FATAL_ERROR "USE_ONEDNN=ON but DNNL_ROOT is not set. Specify -DDNNL_ROOT=...")
    endif()
    if(NOT DEFINED DNNL_LIB_DIR)
      if(FENGWU_ARCH STREQUAL "X86")
        set(DNNL_LIB_DIR "lib")
      else()
        set(DNNL_LIB_DIR "lib64")
      endif()
    endif()
    set(CMAKE_BUILD_WITH_INSTALL_RPATH TRUE)
    set(CMAKE_INSTALL_RPATH "${DNNL_ROOT}/${DNNL_LIB_DIR}")

    add_library(dnnl SHARED IMPORTED)
    set_target_properties(dnnl PROPERTIES
      IMPORTED_LOCATION "${DNNL_ROOT}/${DNNL_LIB_DIR}/libdnnl.so"
      INTERFACE_INCLUDE_DIRECTORIES "${DNNL_ROOT}/include"
    )
    message(STATUS "FengWu: oneDNN ${DNNL_ROOT}/${DNNL_LIB_DIR}")
  endif()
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
  target_link_libraries(fengwu_core PUBLIC OpenMP::OpenMP_C m pthread)
  if(NUMA_LIBRARY)
    target_link_libraries(fengwu_core PUBLIC ${NUMA_LIBRARY})
    target_include_directories(fengwu_core PRIVATE ${NUMA_INCLUDE_DIR})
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
  set(_MATH_LIBS "")
  if(KM_LIBRARY)
    list(APPEND _MATH_LIBS ${KM_LIBRARY})
  endif()
  list(APPEND _MATH_LIBS m)
  if(USE_ONEDNN)
    target_link_libraries(fengwu_operators PUBLIC OpenMP::OpenMP_C ${_MATH_LIBS} dnnl)
    target_include_directories(fengwu_operators PRIVATE ${DNNL_ROOT}/include)
  else()
    target_link_libraries(fengwu_operators PUBLIC OpenMP::OpenMP_C ${_MATH_LIBS})
  endif()
  if(CBLAS_LIBRARY)
    target_link_libraries(fengwu_operators PUBLIC ${CBLAS_LIBRARY})
  endif()
  if(KSVML_LIBRARY)
    target_link_libraries(fengwu_operators PUBLIC ${KSVML_LIBRARY})
  endif()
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
  target_link_libraries(fengwu_api PUBLIC fengwu_model OpenMP::OpenMP_C m)
  if(USE_ONEDNN)
    target_link_libraries(fengwu_api PUBLIC dnnl)
    target_include_directories(fengwu_api PRIVATE ${DNNL_ROOT}/include)
  endif()
  if(NUMA_LIBRARY)
    target_link_libraries(fengwu_api PUBLIC ${NUMA_LIBRARY})
    target_include_directories(fengwu_api PRIVATE ${NUMA_INCLUDE_DIR})
  endif()
  if(CBLAS_LIBRARY)
    target_link_libraries(fengwu_api PUBLIC ${CBLAS_LIBRARY})
  endif()
  if(KSVML_LIBRARY)
    target_link_libraries(fengwu_api PUBLIC ${KSVML_LIBRARY})
  endif()
endif()
