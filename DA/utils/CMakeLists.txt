cmake_minimum_required(VERSION 3.0)

project(da)

message(STATUS "Configuring DA for platform ${DIDA_PLATFORM}")

if (DIDA_PLATFORM STREQUAL "x86")
    include(cmake/x86.cmake)
elseif (DIDA_PLATFORM STREQUAL "kp")
    include(cmake/kp.cmake)
elseif (DIDA_PLATFORM STREQUAL "sw")
    include(cmake/sw.cmake)
else()
    message(FATAL_ERROR "Unsupported DIDA_PLATFORM: ${DIDA_PLATFORM}")
endif()