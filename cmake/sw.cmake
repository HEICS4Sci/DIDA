# Deprecated: use -DDIDA_PLATFORM=sw and include(cmake/DIDA.cmake)
set(DIDA_PLATFORM "sw" CACHE STRING "" FORCE)
include(${CMAKE_CURRENT_LIST_DIR}/DIDA.cmake)
