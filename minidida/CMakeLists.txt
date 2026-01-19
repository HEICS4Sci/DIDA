cmake_minimum_required(VERSION 3.0)

project (minidida.exe C Fortran)

add_subdirectory(LIB/MCT)
add_subdirectory(LIB/string)

include_directories(build/LIB/MCT)
include_directories(build)

add_executable(minidida.exe minidida_drive.F90)
target_link_libraries(minidida.exe mct fortran_string)

