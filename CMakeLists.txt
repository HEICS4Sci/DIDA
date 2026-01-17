cmake_minimum_required(VERSION 3.0)

project (dida.exe C Fortran)

message(STATUS "Configuring DIDA for platform ${DIDA_PLATFORM}")

if (DIDA_PLATFORM STREQUAL "x86")
    add_compile_definitions(DIDA_X86)
    include(cmake/x86.cmake)
elseif (DIDA_PLATFORM STREQUAL "kp")
    add_compile_definitions(DIDA_KP)
    include(cmake/kp.cmake)
elseif (DIDA_PLATFORM STREQUAL "sw")
    add_compile_definitions(DIDA_SW)
    include(cmake/sw.cmake)
else()
    message(FATAL_ERROR "Unsupported DIDA_PLATFORM: ${DIDA_PLATFORM}")
endif()