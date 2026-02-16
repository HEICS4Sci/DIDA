# Deprecated: use include(cmake/DA_utils.cmake) with DIDA_PLATFORM set by parent
set(DIDA_PLATFORM "x86" CACHE STRING "" FORCE)
include(${CMAKE_CURRENT_LIST_DIR}/DA_utils.cmake)
