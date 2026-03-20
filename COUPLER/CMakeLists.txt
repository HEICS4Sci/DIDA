cmake_minimum_required(VERSION 3.0)

include_directories($PROJECT_SOURCE_DIR/build/LIB/string)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
  add_definitions(-DINTEL)
endif ()

set (source_files
     ../LIB/flogger/src/face_mod.F90
     src/module_coupler_config.F90
     src/module_coupler_log.F90
     src/dida_timing_mod.F90
     src/module_coupler.F90
    )

add_library(coupler ${source_files})
target_link_libraries(coupler mct fortran_container fortran_string ${MPI_Fortran_LIBRARIES})
