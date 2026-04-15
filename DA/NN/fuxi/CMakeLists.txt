cmake_minimum_required(VERSION 3.14)
project(FuxiCpp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(OpenMP REQUIRED)

# NUMA: -DNUMA_ROOT > ENV{NUMA_ROOT} > system paths
if(DEFINED ENV{NUMA_ROOT} AND NOT NUMA_ROOT)
  set(NUMA_ROOT "$ENV{NUMA_ROOT}" CACHE PATH "NUMA install prefix (from env)")
endif()
find_path(NUMA_INCLUDE_DIR NAMES numa.h
  HINTS ${NUMA_ROOT}/include PATHS /usr/include)
find_library(NUMA_LIBRARY NAMES numa
  HINTS ${NUMA_ROOT}/lib ${NUMA_ROOT}/lib64 ${NUMA_ROOT}
  PATHS /usr/lib /usr/lib64 /usr/lib/x86_64-linux-gnu /usr/lib/aarch64-linux-gnu)
if(NUMA_INCLUDE_DIR AND NUMA_LIBRARY)
  message(STATUS "Fuxi: NUMA ${NUMA_LIBRARY}")
else()
  message(FATAL_ERROR "Fuxi: NUMA not found: NUMA_INCLUDE_DIR='${NUMA_INCLUDE_DIR}', NUMA_LIBRARY='${NUMA_LIBRARY}'")
endif()

option(FUXI_VERBOSE "Enable verbose output" OFF)
option(FUXI_PERFTEST "Enable performance test output" OFF)
option(FUXI_OPTIMIZE "Enable -O3 optimization" ON)
option(FUXI_BUILD_TOOLS "Build standalone fuxi tools (main/check/test)" ${PROJECT_IS_TOP_LEVEL})

if(FUXI_VERBOSE)
  add_compile_definitions(FUXI_VERBOSE)
endif()
if(FUXI_PERFTEST)
  add_compile_definitions(FUXI_PERFTEST)
endif()

if(FUXI_OPTIMIZE)
  if(MSVC)
    add_compile_options(/O2)
  else()
    add_compile_options(-O3)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64|arm64")
      add_compile_options(-march=armv8.6-a+sve2+bf16+i8mm)
    endif()
  endif()
endif()

set(KML_ROOT "/work_ssd/software/HPCKit/25.2.1/kml/gcc")
set(KDNN_ROOT "/work_ssd/software/HPCKit/25.2.1/kudnn/gcc")
set(ONEDNN_ROOT "/home/share/zhouyongxiao/share/fuxi-lib/onednn")
# 旧 oneDNN（暂时保留）
# set(ONEDNN_ROOT "/home/share/zhouyongxiao/share/fengwu-lib/gcc")

find_path(KML_INCLUDE_DIRS NAMES kblas.h PATHS "${KML_ROOT}/include" NO_DEFAULT_PATH)
find_path(KDNN_INCLUDE_DIRS NAMES kdnn.hpp PATHS "${KDNN_ROOT}/include" NO_DEFAULT_PATH)
find_path(ONEDNN_INCLUDE_DIRS NAMES dnnl.hpp PATHS "${ONEDNN_ROOT}/include" NO_DEFAULT_PATH)

find_library(KBLAS_LIBRARY NAMES kblas PATHS "${KML_ROOT}/lib/sme/kblas/multi" NO_DEFAULT_PATH)
find_library(KDNN_LIBRARY NAMES kdnn PATHS "${KDNN_ROOT}/lib" NO_DEFAULT_PATH)
set(_ONEDNN_LIB_HINT0 "${ONEDNN_ROOT}/lib64")
# 旧 oneDNN 旧目录（暂时保留）
# set(_ONEDNN_LIB_HINT0 "${ONEDNN_ROOT}/.")
find_library(ONEDNN_LIBRARY NAMES dnnl PATHS "${_ONEDNN_LIB_HINT0}" "${ONEDNN_ROOT}/lib64" "${ONEDNN_ROOT}/lib" NO_DEFAULT_PATH)

message(STATUS "Fuxi: KML_ROOT=${KML_ROOT}")
message(STATUS "Fuxi: KDNN_ROOT=${KDNN_ROOT}")
message(STATUS "Fuxi: ONEDNN_ROOT=${ONEDNN_ROOT}")

if(NOT KML_INCLUDE_DIRS OR NOT KDNN_INCLUDE_DIRS OR NOT ONEDNN_INCLUDE_DIRS)
  message(FATAL_ERROR "Fuxi: include path not found (KML/KuDNN/oneDNN): KML_INCLUDE_DIRS='${KML_INCLUDE_DIRS}', KDNN_INCLUDE_DIRS='${KDNN_INCLUDE_DIRS}', ONEDNN_INCLUDE_DIRS='${ONEDNN_INCLUDE_DIRS}'")
endif()
if(NOT KBLAS_LIBRARY OR NOT KDNN_LIBRARY OR NOT ONEDNN_LIBRARY)
  message(FATAL_ERROR "Fuxi: library not found (kblas/kdnn/dnnl): KBLAS_LIBRARY='${KBLAS_LIBRARY}', KDNN_LIBRARY='${KDNN_LIBRARY}', ONEDNN_LIBRARY='${ONEDNN_LIBRARY}'")
endif()

if(NOT APPLE)
  get_filename_component(KBLAS_LIB_DIR "${KBLAS_LIBRARY}" DIRECTORY)
  get_filename_component(KDNN_LIB_DIR "${KDNN_LIBRARY}" DIRECTORY)
  get_filename_component(ONEDNN_LIB_DIR "${ONEDNN_LIBRARY}" DIRECTORY)
  set(CMAKE_INSTALL_RPATH "${KBLAS_LIB_DIR};${KDNN_LIB_DIR};${ONEDNN_LIB_DIR}")
  set(CMAKE_BUILD_WITH_INSTALL_RPATH TRUE)
endif()

file(GLOB FUXI_ALL_SOURCES "src/*.cpp")
set(FUXI_TOOL_SOURCES "src/main.cpp" "src/check.cpp" "src/test.cpp")
set(FUXI_API_SOURCE "src/fuxi_api.cpp")
list(REMOVE_ITEM FUXI_ALL_SOURCES ${FUXI_TOOL_SOURCES})
list(REMOVE_ITEM FUXI_ALL_SOURCES ${FUXI_API_SOURCE})

add_library(FuxiCppCore STATIC ${FUXI_ALL_SOURCES})
target_include_directories(FuxiCppCore
  PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include"
  PRIVATE "${KML_INCLUDE_DIRS}" "${KDNN_INCLUDE_DIRS}" "${ONEDNN_INCLUDE_DIRS}" "${NUMA_INCLUDE_DIR}"
)
target_link_libraries(FuxiCppCore
  PUBLIC OpenMP::OpenMP_CXX ${NUMA_LIBRARY} ${KDNN_LIBRARY} ${KBLAS_LIBRARY} ${ONEDNN_LIBRARY} m stdc++
)

add_library(fuxi_api STATIC ${FUXI_API_SOURCE})
target_include_directories(fuxi_api
  PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include"
  PRIVATE "${KML_INCLUDE_DIRS}" "${KDNN_INCLUDE_DIRS}" "${ONEDNN_INCLUDE_DIRS}" "${NUMA_INCLUDE_DIR}"
)
target_link_libraries(fuxi_api PUBLIC FuxiCppCore)

if(FUXI_BUILD_TOOLS)
  foreach(target_name IN ITEMS main check test)
    add_executable(${target_name} "src/${target_name}.cpp")
    target_include_directories(${target_name} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    target_link_libraries(${target_name} PRIVATE fuxi_api)
  endforeach()
endif()