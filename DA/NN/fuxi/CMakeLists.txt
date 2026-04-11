cmake_minimum_required(VERSION 3.14)
project(FuxiCpp LANGUAGES CXX)

# 设置 C++17 标准
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ==============================================================================
# 1. 查找依赖与编译选项
# ==============================================================================

# 查找 OpenMP 
find_package(OpenMP REQUIRED)

# 查找 libnuma
find_library(NUMA_LIBRARY NAMES numa REQUIRED)

# 性能与优化选项
option(FUXI_VERBOSE "Enable verbose output" OFF)
option(FUXI_PERFTEST "Enable performance test output" ON)
option(FUXI_OPTIMIZE "Enable -O3 optimization" ON)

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
        add_compile_options(-O3 -march=armv8-a+sve) # 针对鲲鹏开启架构优化
    endif()
endif()

# ==============================================================================
# 2. 库路径定义 (KML, KuDNN, oneDNN)
# ==============================================================================

set(KML_ROOT "/work_ssd/software/HPCKit/25.2.1/kml/gcc")
set(KDNN_ROOT "/work_ssd/software/HPCKit/25.2.1/kudnn/gcc")
set(ONEDNN_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/3rdparty/onednn")

# --- 查找 KML & KuDNN ---
# 自动探测头文件
find_path(KML_INCLUDE_DIRS NAMES kblas.h PATHS ${KML_ROOT}/include NO_DEFAULT_PATH)
find_path(KDNN_INCLUDE_DIRS NAMES kdnn.hpp PATHS ${KDNN_ROOT}/include NO_DEFAULT_PATH)

# 查找库文件：注意 NAMES 不要带 lib 和 .so
find_library(KBLAS_LIBRARY 
    NAMES kblas 
    PATHS ${KML_ROOT}/lib/sme/kblas/multi 
    NO_DEFAULT_PATH
)
find_library(KDNN_LIBRARY 
    NAMES kdnn 
    PATHS ${KDNN_ROOT}/lib 
    NO_DEFAULT_PATH
)

# ==============================================================================
# 3. 配置 RPATH (运行时库路径)
# ==============================================================================
# 将所有 .so 目录加入 RPATH，这样运行时就不需要导出 LD_LIBRARY_PATH
if(NOT APPLE)
    set(KML_LIB_DIR "${KML_ROOT}/lib/sme/kblas/multi")
    set(KDNN_LIB_DIR "${KDNN_ROOT}/lib")
    set(ONEDNN_LIB_DIR "${ONEDNN_ROOT}/lib64")
    
    set(CMAKE_INSTALL_RPATH "${KML_LIB_DIR};${KDNN_LIB_DIR};${ONEDNN_LIB_DIR}")
    set(CMAKE_BUILD_WITH_INSTALL_RPATH TRUE)
endif()

# ==============================================================================
# 4. 创建 IMPORTED 目标 (推荐做法)
# ==============================================================================
# oneDNN
add_library(dnnl SHARED IMPORTED)
set_target_properties(dnnl PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${ONEDNN_ROOT}/include"
    IMPORTED_LOCATION "${ONEDNN_ROOT}/lib64/libdnnl.so"
)

# ==============================================================================
# 5. 源码与目标管理
# ==============================================================================
file(GLOB ALL_SOURCES "src/*.cpp")
set(MAIN_FILES "src/main.cpp" "src/check.cpp" "src/test.cpp")
list(REMOVE_ITEM ALL_SOURCES ${MAIN_FILES})

# 编译核心库
if(ALL_SOURCES)
    add_library(FuxiCppCore STATIC ${ALL_SOURCES})
    target_include_directories(FuxiCppCore PUBLIC 
        ${CMAKE_CURRENT_SOURCE_DIR}/include
        ${KML_INCLUDE_DIRS}
        ${KDNN_INCLUDE_DIRS}
    )
    
    # 链接顺序：kdnn -> kblas -> openmp -> math -> stdc++
    target_link_libraries(FuxiCppCore PUBLIC 
        dnnl 
        OpenMP::OpenMP_CXX
        ${NUMA_LIBRARY}
        ${KDNN_LIBRARY}    # KuDNN 在前
        ${KBLAS_LIBRARY}   # KBLAS 在后 (被依赖)
        m                  # 显式链接数学库，解决部分符号未定义
        stdc++             # 显式链接标准库，解决 GLIBCXX 版本冲突
    )
endif()

# ==============================================================================
# 6. 创建执行文件
# ==============================================================================
set(EXEC_TARGETS main check test)

foreach(target_name IN LISTS EXEC_TARGETS)
    add_executable(${target_name} src/${target_name}.cpp)
    target_include_directories(${target_name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
    
    # 继承 FuxiCppCore 的所有配置
    if(ALL_SOURCES)
        target_link_libraries(${target_name} PRIVATE FuxiCppCore)
    else()
        # 如果没有核心库，直接链接所有依赖
        target_link_libraries(${target_name} PRIVATE 
            dnnl OpenMP::OpenMP_CXX ${NUMA_LIBRARY}
            ${KDNN_LIBRARY} ${KBLAS_LIBRARY} m stdc++
        )
    endif()
endforeach()