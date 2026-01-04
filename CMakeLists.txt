cmake_minimum_required(VERSION 3.0)

project (dida.exe C Fortran)

message(STATUS "Configuring DIDA for platform ${DIDA_PLATFORM}")

if (DIDA_PLATFORM STREQUAL "x86")
    include(x86.cmake)
elseif (DIDA_PLATFORM STREQUAL "sw")
    include(sw.cmake)
else()
    message(FATAL_ERROR "Unsupported DIDA_PLATFORM: ${DIDA_PLATFORM}")
endif()