# =============================================================================
# libperlin：C + Fortran（含 flogger/string 依赖），供 dida 与 Python ctypes 共用。
# 约定：
# - dida 使用静态库 libperlin.a，并定义 PERLIN_USE_GPTL
# - python ctypes 使用共享库 libperlin.so，不定义 PERLIN_USE_GPTL
# 与 DIDA_BUILD_STATIC_LIB 无关，始终同时构建两种产物。
# =============================================================================
set(perlin_c_sources
  ${CMAKE_CURRENT_SOURCE_DIR}/src/perlin_sphere.c
  ${CMAKE_CURRENT_SOURCE_DIR}/src/noise.c
)
set(perlin_f_sources
  perlin_c_interface.F90
  perlin_ensemble.F90
)

# dida: static libperlin.a + PERLIN_USE_GPTL
add_library(perlin STATIC ${perlin_c_sources} ${perlin_f_sources})
set_target_properties(perlin PROPERTIES OUTPUT_NAME "perlin" PREFIX "lib")
target_include_directories(perlin PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_definitions(perlin PRIVATE PERLIN_USE_GPTL)
target_link_libraries(perlin PRIVATE flogger fortran_string ${MPI_Fortran_LIBRARIES} m)
set_target_properties(perlin PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/perlin_static")
message(STATUS "perlin(dida): STATIC libperlin.a with PERLIN_USE_GPTL")

# python: shared libperlin.so without PERLIN_USE_GPTL
add_library(perlin_python SHARED ${perlin_c_sources} ${perlin_f_sources})
set_target_properties(perlin_python PROPERTIES OUTPUT_NAME "perlin" PREFIX "lib")
target_include_directories(perlin_python PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(perlin_python PRIVATE flogger fortran_string ${MPI_Fortran_LIBRARIES} m)
set_target_properties(perlin_python PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/perlin_shared")
message(STATUS "perlin(python): SHARED libperlin.so without PERLIN_USE_GPTL")

# -Wall 仅 GCC 支持；Intel ifx 会报 "ignoring option '-W'; argument is of wrong type"
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(perlin PRIVATE -O3 -g -Wall)
  target_compile_options(perlin_python PRIVATE -O3 -g -Wall)
else()
  target_compile_options(perlin PRIVATE -O3 -g)
  target_compile_options(perlin_python PRIVATE -O3 -g)
endif()

install(TARGETS perlin perlin_python LIBRARY DESTINATION lib ARCHIVE DESTINATION lib RUNTIME DESTINATION bin)
