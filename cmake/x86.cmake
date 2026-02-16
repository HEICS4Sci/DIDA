# Deprecated: use -DDIDA_PLATFORM=x86 and include(cmake/DIDA.cmake)
set(DIDA_PLATFORM "x86" CACHE STRING "" FORCE)
include(${CMAKE_CURRENT_LIST_DIR}/DIDA.cmake)
