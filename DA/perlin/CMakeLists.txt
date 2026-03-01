# =============================================================================
# libperlin.so：C + Fortran（含 flogger/string 依赖），供 dida 与 Python ctypes 共用
# =============================================================================
set(PERLIN_C_DIR ${CMAKE_SOURCE_DIR}/LIB/perlin)
set(perlin_c_sources
  ${PERLIN_C_DIR}/src/perlin_sphere.c
  ${PERLIN_C_DIR}/src/noise.c
)
set(perlin_f_sources
  perlin_c_interface.F90
  perlin_ensemble.F90
)

add_library(perlin SHARED ${perlin_c_sources} ${perlin_f_sources})
set_target_properties(perlin PROPERTIES OUTPUT_NAME "perlin" PREFIX "lib")
target_include_directories(perlin PUBLIC ${PERLIN_C_DIR}/include)
# -Wall 仅 GCC 支持；Intel ifx 会报 "ignoring option '-W'; argument is of wrong type"
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(perlin PRIVATE -O3 -g -Wall)
else()
  target_compile_options(perlin PRIVATE -O3 -g)
endif()
target_link_libraries(perlin PRIVATE flogger fortran_string ${MPI_Fortran_LIBRARIES} m)

install(TARGETS perlin LIBRARY DESTINATION lib ARCHIVE DESTINATION lib RUNTIME DESTINATION bin)
