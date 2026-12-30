cmake_minimum_required(VERSION 3.0)

include_directories($PROJECT_SOURCE_DIR/build/LIB/string)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
  add_definitions(-DINTEL)
endif ()

# FusionEngine tensor-store transport (comm_middleware='fe', two engine-launched
# tasks). OFF keeps the legacy gt/gtc/mct build; module_fe_coupler.F90 then
# compiles stubs that abort with an actionable message if 'fe' is requested.
option(WITH_FE_SDK "Build the FusionEngine data transport into the coupler" OFF)

set (source_files
     ../LIB/flogger/src/face_mod.F90
     src/module_coupler_config.F90
     src/module_coupler_log.F90
     src/dida_timing_mod.F90
     src/module_coupler.F90
     src/module_pair_layout.F90
     src/module_fe_coupler.F90
     src/module_dragon_coupler.F90
    )

option(DIDA_FE_AUDIT "Log per-peer payload SHA-256 for FE validation" OFF)
if (WITH_FE_SDK AND DIDA_FE_AUDIT)
  list(APPEND source_files src/fe_trace.c)
  add_definitions(-DDIDA_FE_AUDIT)
endif ()
add_library(coupler ${source_files})
target_link_libraries(coupler mct fortran_container fortran_string ${MPI_Fortran_LIBRARIES})

if (WITH_DRAGONHPC)
  if (NOT EXISTS "${DRAGON_ROOT}/include/dragon/ext_attach.h" OR
      NOT EXISTS "${DRAGON_ROOT}/lib/libdragon.so")
    message(FATAL_ERROR "WITH_DRAGONHPC=ON requires DRAGON_ROOT=<Dragon package directory>")
  endif ()
  add_library(dida_dragon_client STATIC src/dragon_transport.cpp)
  target_compile_features(dida_dragon_client PRIVATE cxx_std_17)
  target_include_directories(dida_dragon_client PRIVATE "${DRAGON_ROOT}/include")
  target_link_libraries(dida_dragon_client PUBLIC "${DRAGON_ROOT}/lib/libdragon.so")
  target_compile_definitions(coupler PRIVATE WITH_DRAGONHPC)
  target_link_libraries(coupler dida_dragon_client)
endif ()

if (WITH_FE_SDK)
  if (DIDA_FE_AUDIT)
    target_link_libraries(coupler crypto)
  endif ()
  if (NOT FE_SDK_ROOT)
    message(FATAL_ERROR "WITH_FE_SDK=ON requires FE_SDK_ROOT=<engine SDK build output> (contains include/ and lib/libfusionengine_data.a)")
  endif ()
  include_directories(${FE_SDK_ROOT}/include)
  # Earlier tensor-store SDKs support point-to-point exchange but do not
  # export the collective types in fusionengine_data.mod.
  file(STRINGS "${FE_SDK_ROOT}/include/fusionengine_data.h" fe_a2av_api REGEX "fs_data_alltoallv_f32")
  if (NOT fe_a2av_api)
    target_compile_definitions(coupler PRIVATE DIDA_FE_PUTGET_ONLY)
  endif ()
  add_definitions(-DWITH_FE_SDK)
  # Fortran wrapper first: it references the C core in libfusionengine_data.a
  target_link_libraries(coupler ${FE_SDK_ROOT}/lib/libfusionengine_fortran.a
                               ${FE_SDK_ROOT}/lib/libfusionengine_data.a)
endif ()
