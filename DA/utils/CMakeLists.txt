cmake_minimum_required(VERSION 3.8.0)
project(da LANGUAGES C Fortran)

message(STATUS "Configuring DA for platform ${DIDA_PLATFORM}")

if(NOT DIDA_PLATFORM)
  message(FATAL_ERROR "DIDA_PLATFORM must be set by parent (x86, kp, sw)")
endif()

# Unified DA/utils configuration: x86, kp, sw (uses DIDA_PLATFORM from parent)
if(DIDA_PLATFORM STREQUAL "sw")
  set(_is_sw_platform 1)
  if(DEFINED MASTER AND MASTER)
    set(_is_sw_master 1)
  else()
    set(_is_sw_master 0)
  endif()
else()
  set(_is_sw_platform 0)
  set(_is_sw_master 0)
endif()

# Print Fortran compiler flags for debugging
message(STATUS "DA/utils Fortran Compiler: ${CMAKE_Fortran_COMPILER_ID} ${CMAKE_Fortran_COMPILER_VERSION}")
message(STATUS "DA/utils CMAKE_Fortran_FLAGS: ${CMAKE_Fortran_FLAGS}")

# Fortran flags for DA sources
if(DIDA_PLATFORM STREQUAL "x86")
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -g -traceback -fp-model precise")
elseif(DIDA_PLATFORM STREQUAL "kp")
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -g")
  else()
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -g -fp-model precise")
  endif()
elseif(DIDA_PLATFORM STREQUAL "sw")
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -g -fcray-pointer")
endif()

set(utils_files
  grid_transfer.F90
  pro_info.F90
  da_namelist_mod.F90
  splitchar.F90
  var_info.F90
  vert_coord_mod.F90
  randn_mod.F90
  mkdir_p_mod.F90
  mkdir_p.c
  da_output.F90
)
# KP：内存池（my_mempool + Fortran binding）；x86、sw 不编译
if(DIDA_PLATFORM STREQUAL "kp")
  list(APPEND utils_files
    my_mempool.c
    my_mempool_mod.F90
    ../LETKF/src/letkf_evd_bench.c
  )
  message(STATUS "DA/utils: KP — my_mempool + evd bench C API + libnuma enabled")
endif()

# KP：NUMA 头文件与库（与 DA/NN/fengwu/CMakeLists.txt 一致：-DNUMA_ROOT / ENV{NUMA_ROOT} + find_path/find_library）
if(DIDA_PLATFORM STREQUAL "kp")
  if(DEFINED ENV{NUMA_ROOT} AND NOT NUMA_ROOT)
    set(NUMA_ROOT "$ENV{NUMA_ROOT}" CACHE PATH "NUMA install prefix (from env)")
  endif()
  set(_DA_NUMA_INC_HINTS ${NUMA_ROOT}/include /usr/include)
  if(DEFINED ENV{CPATH})
    string(REPLACE ":" ";" _da_numa_cpath "$ENV{CPATH}")
    list(APPEND _DA_NUMA_INC_HINTS ${_da_numa_cpath})
  endif()
  if(DEFINED ENV{C_INCLUDE_PATH})
    string(REPLACE ":" ";" _da_numa_cincl "$ENV{C_INCLUDE_PATH}")
    list(APPEND _DA_NUMA_INC_HINTS ${_da_numa_cincl})
  endif()
  find_path(NUMA_INCLUDE_DIR NAMES numa.h HINTS ${_DA_NUMA_INC_HINTS})
  set(_DA_NUMA_LIB_HINTS ${NUMA_ROOT}/lib ${NUMA_ROOT}/lib64 ${NUMA_ROOT})
  if(DEFINED ENV{LIBRARY_PATH})
    string(REPLACE ":" ";" _da_numa_lp "$ENV{LIBRARY_PATH}")
    list(APPEND _DA_NUMA_LIB_HINTS ${_da_numa_lp})
  endif()
  find_library(NUMA_LIBRARY NAMES numa
    HINTS ${_DA_NUMA_LIB_HINTS}
    PATHS /usr/lib /usr/lib64 /usr/lib/x86_64-linux-gnu /usr/lib/aarch64-linux-gnu)
  if(NUMA_INCLUDE_DIR AND NUMA_LIBRARY)
    message(STATUS "DA/utils: NUMA ${NUMA_LIBRARY} (include ${NUMA_INCLUDE_DIR})")
  else()
    message(FATAL_ERROR "DA/utils KP: numa.h / libnuma not found. Set -DNUMA_ROOT=<prefix> or export NUMA_ROOT (e.g. HPCKit sysroot with include/numa.h and lib/libnuma.so).")
  endif()
endif()

if(DIDA_PLATFORM STREQUAL "sw")
  set(letkf_core_file
    ../LETKF/src/letkf_workspace.F90
    ../LETKF/src/letkf_core.F90
    ../LETKF/src/letkf_core_batch.F90
    ../LETKF/src/letkf_core_mpal.F90
  )
  set(letkf_files
    ../LETKF/src/letkf.F90
    ../LETKF/src/read_obs_mod.F90
  )
else()
  set(letkf_core_file
    ../LETKF/src/check_nan_mod.F90
    ../LETKF/src/letkf_workspace.F90
    ../LETKF/src/letkf_core.F90
    #../LETKF/src/letkf_core_batch.F90
    #../LETKF/src/letkf_core_mpal.F90
  )
  if(DIDA_PLATFORM STREQUAL "kp")
    list(APPEND letkf_core_file
      ../LETKF/src/my_pjb.c
      ../LETKF/src/chevd.c
    )
  endif()
  set(letkf_files
    ../LETKF/src/check_nan_mod.F90
    ../LETKF/src/letkf.F90
    ../LETKF/src/read_obs_mod.F90
  )
endif()

add_subdirectory(../NN/fengwu ${CMAKE_BINARY_DIR}/NN_fengwu)
add_subdirectory(../NN/fuxi ${CMAKE_BINARY_DIR}/NN_fuxi)

if(DIDA_PLATFORM STREQUAL "sw")
  set(dnn_files
    ../EnDNN/src/module_da_config.F90
    ../EnDNN/src/module_da_coupler.F90
    ../EnDNN/src/module_da_parallel.F90
    ../NN/src/fengwu_fortran.f90
    ../NN/src/module_nn_coupler.F90
  )
else()
  set(dnn_files
    ../EnDNN/src/module_da_config.F90
    ../EnDNN/src/module_da_coupler.F90
    ../EnDNN/src/module_da_parallel.F90
    ../perlin/perlin_c_interface.F90
    ../perlin/perlin_ensemble.F90
    ../NN/src/fengwu_fortran.f90
    ../NN/src/fuxi_fortran.F90
    ../NN/src/module_nn_coupler.F90
  )
endif()

add_library(utils ${utils_files})
if(_is_sw_platform)
  target_link_libraries(utils atm coupler fiona flogger fortran_string netcdff netcdf hdf5_hl hdf5 z ${MPI_Fortran_LIBRARIES})
elseif(DIDA_PLATFORM STREQUAL "kp")
  target_include_directories(utils PRIVATE ${NUMA_INCLUDE_DIR})
  target_link_libraries(utils atm coupler fiona flogger fortran_string ${NUMA_LIBRARY} ${MPI_Fortran_LIBRARIES})
else()
  target_link_libraries(utils atm coupler fiona flogger fortran_string ${MPI_Fortran_LIBRARIES})
endif()

add_library(letkf_core ${letkf_core_file})
if(_is_sw_platform)
  if(_is_sw_master)
    target_link_libraries(letkf_core swhgemm mpal rpe lapack swlapack mylib swblas sw_evd m_slave tmglib)
  else()
    target_link_libraries(letkf_core swhgemm mpal rpe lapack swlapack mylib swblas sw_evd m_slave)
  endif()
else()
  target_link_libraries(letkf_core flogger)
endif()
# KP：letkf_workspace 使用 my_mempool_mod（由 utils 编译），须先构建 utils
if(DIDA_PLATFORM STREQUAL "kp")
  add_dependencies(letkf_core utils)
endif()

add_library(letkf ${letkf_files})
if(_is_sw_platform)
  if(_is_sw_master)
    target_link_libraries(letkf letkf_core atm utils atm flogger coupler mpal rpe m ${MPI_Fortran_LIBRARIES})
  else()
    target_link_libraries(letkf letkf_core atm utils atm flogger coupler mpal rpe m_slave ${MPI_Fortran_LIBRARIES})
  endif()
else()
  target_link_libraries(letkf letkf_core atm utils atm coupler ${MPI_Fortran_LIBRARIES})
endif()

add_library(da ${dnn_files})
# dnn_files 在 x86/kp 下含 perlin_ensemble.F90，与 libperlin 中同文件为第二次编译；
# 须与 DA/perlin 的 option(PERLIN_USE_GPTL) 一致，否则 timing 里只有 generate_members_main 无 perlin_*。
if(PERLIN_USE_GPTL)
  target_compile_definitions(da PRIVATE PERLIN_USE_GPTL)
endif()
if(ENABLE_ASAN)
  target_compile_options(da PRIVATE -fsanitize=address -fno-omit-frame-pointer)
  message(STATUS "DA: AddressSanitizer enabled for da (nn_coupler, fengwu_fortran)")
endif()
if(DIDA_PLATFORM STREQUAL "x86")
  target_link_libraries(da letkf letkf_core utils atm flogger coupler pnetcdf mpal rpe cadnaF perlin fengwu_api fuxi_api gtc stdc++ ${MPI_Fortran_LIBRARIES})
elseif(DIDA_PLATFORM STREQUAL "kp")
  set(_kp_da_libs letkf letkf_core utils atm flogger coupler perlin fengwu_api fuxi_api gtc stdc++ ${MPI_Fortran_LIBRARIES})
  if(_pnetcdf_found)
    list(APPEND _kp_da_libs pnetcdf)
  endif()
  target_link_libraries(da ${_kp_da_libs})
elseif(DIDA_PLATFORM STREQUAL "sw")
  target_link_libraries(da letkf utils atm coupler fengwu_api fuxi_api m_slave swdnn swblas2 gtc stdc++ ${MPI_Fortran_LIBRARIES})
else()
  target_link_libraries(da letkf letkf_core utils atm flogger coupler gtc stdc++ ${MPI_Fortran_LIBRARIES})
endif()
