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
     src/module_fe_coupler.F90
     src/module_sr_coupler.F90
    )

add_library(coupler ${source_files})
target_link_libraries(coupler mct fortran_container fortran_string ${MPI_Fortran_LIBRARIES})

if (WITH_FE_SDK)
  if (NOT FE_SDK_ROOT)
    message(FATAL_ERROR "WITH_FE_SDK=ON requires FE_SDK_ROOT=<engine SDK build output> (contains include/ and lib/libfusionengine_data.a)")
  endif ()
  include_directories(${FE_SDK_ROOT}/include)
  add_definitions(-DWITH_FE_SDK)
  # Fortran wrapper first: it references the C core in libfusionengine_data.a
  target_link_libraries(coupler ${FE_SDK_ROOT}/lib/libfusionengine_fortran.a
                               ${FE_SDK_ROOT}/lib/libfusionengine_data.a)
endif ()
# SmartSim/SmartRedis direct transport (comm_middleware='smartsim'). Uses the
# official SmartRedis Fortran client from SMARTREDIS_ROOT (include/ with
# smartredis_client.mod + enum_fortran.inc, lib64/ with libsmartredis-fortran.so).
option(WITH_SMARTREDIS "Build the SmartRedis direct transport into the coupler" OFF)
if (WITH_SMARTREDIS)
  if (NOT SMARTREDIS_ROOT)
    message(FATAL_ERROR "WITH_SMARTREDIS=ON requires SMARTREDIS_ROOT=<official SmartRedis install> (include/ + lib64/libsmartredis-fortran.so)")
  endif ()
  if (NOT EXISTS ${SMARTREDIS_ROOT}/lib64/libsmartredis-fortran.so)
    message(FATAL_ERROR "SMARTREDIS_ROOT=${SMARTREDIS_ROOT} has no lib64/libsmartredis-fortran.so")
  endif ()
  include_directories(${SMARTREDIS_ROOT}/include)
  add_definitions(-DWITH_SMARTREDIS)
  target_link_libraries(coupler ${SMARTREDIS_ROOT}/lib64/libsmartredis-fortran.so
                               ${SMARTREDIS_ROOT}/lib64/libsmartredis.so)
  set_target_properties(coupler PROPERTIES BUILD_RPATH ${SMARTREDIS_ROOT}/lib64)
endif ()
