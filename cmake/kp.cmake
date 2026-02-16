# Deprecated: use -DDIDA_PLATFORM=kp and include(cmake/DIDA.cmake)
set(DIDA_PLATFORM "kp" CACHE STRING "" FORCE)
include(${CMAKE_CURRENT_LIST_DIR}/DIDA.cmake)
