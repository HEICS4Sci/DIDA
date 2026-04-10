# =============================================================================
# libperlin：C + Fortran（含 flogger/string 依赖），供 dida 与 Python ctypes 共用。
# DIDA_BUILD_STATIC_LIB=ON 时为 STATIC（.a）；否则 SHARED（.so，便于 ctypes）。
# C 源码已迁入 DA/perlin/src，不再使用 LIB/perlin
# =============================================================================
set(perlin_c_sources
  ${CMAKE_CURRENT_SOURCE_DIR}/src/perlin_sphere.c
  ${CMAKE_CURRENT_SOURCE_DIR}/src/noise.c
)
set(perlin_f_sources
  perlin_c_interface.F90
  perlin_ensemble.F90
)

# 与顶层 DIDA_BUILD_STATIC_LIB 一致：默认 SHARED（Python ctypes）；静态库模式用 STATIC
if(DIDA_BUILD_STATIC_LIB)
  add_library(perlin STATIC ${perlin_c_sources} ${perlin_f_sources})
else()
  add_library(perlin SHARED ${perlin_c_sources} ${perlin_f_sources})
endif()
set_target_properties(perlin PROPERTIES OUTPUT_NAME "perlin" PREFIX "lib")
target_include_directories(perlin PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
# -Wall 仅 GCC 支持；Intel ifx 会报 "ignoring option '-W'; argument is of wrong type"
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(perlin PRIVATE -O3 -g -Wall)
else()
  target_compile_options(perlin PRIVATE -O3 -g)
endif()

# GPTL 计时：默认开启（dida.exe 链接 gptl）；Python ctypes 编译时 -DPERLIN_USE_GPTL=OFF 关闭
option(PERLIN_USE_GPTL "Enable GPTL timing in perlin" ON)
if(PERLIN_USE_GPTL)
  target_compile_definitions(perlin PRIVATE PERLIN_USE_GPTL)
  message(STATUS "perlin: PERLIN_USE_GPTL=ON (编译定义 PERLIN_USE_GPTL，启用 GPTL 计时)")
else()
  message(STATUS "perlin: PERLIN_USE_GPTL=OFF (未定义 PERLIN_USE_GPTL，GPTL 计时关闭)")
endif()

target_link_libraries(perlin PRIVATE flogger fortran_string ${MPI_Fortran_LIBRARIES} m)

install(TARGETS perlin LIBRARY DESTINATION lib ARCHIVE DESTINATION lib RUNTIME DESTINATION bin)
