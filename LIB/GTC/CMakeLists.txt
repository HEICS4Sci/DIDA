project(gtc LANGUAGES CXX Fortran)

# WITH_FE_SDK / FE_SDK_ROOT are options of COUPLER, which the top level
# configures right before this directory. They are set here on the gtc target
# itself: directory-scoped include paths and definitions of COUPLER do not
# reach this sibling, and DA/NN reach the FusionEngine transport through gtc.
if (WITH_FE_SDK)
  if (NOT FE_SDK_ROOT)
    message(FATAL_ERROR "WITH_FE_SDK=ON requires FE_SDK_ROOT=<engine SDK build output>")
  endif ()
  if (NOT EXISTS "${FE_SDK_ROOT}/include/fusionengine_data.h"
      OR NOT EXISTS "${FE_SDK_ROOT}/lib/libfusionengine_data.a")
    message(FATAL_ERROR "FE_SDK_ROOT=${FE_SDK_ROOT} lacks include/fusionengine_data.h or lib/libfusionengine_data.a")
  endif ()
endif ()

set(gtc_files
  fortran/api_fortran.F90
  src/util.cpp
  src/grid.cpp
  src/trans.cpp
  src/trans_naive.cpp
  src/trans_2stage.cpp
  src/trans_mstage.cpp
  src/mstage_route.cpp
  src/mstage_plan.cpp
  src/trans_fe.cpp
  src/trans_fe_run.cpp
)
add_library(gtc ${gtc_files})
option(DIDA_GTC_TRACE "Trace stage times and peer volumes for GTC transport comparisons" OFF)
if (DIDA_GTC_TRACE)
  target_compile_definitions(gtc PRIVATE DIDA_GTC_TRACE)
endif()
target_compile_options(gtc PRIVATE -O3 -g -Wall -fPIC)
target_include_directories(gtc PUBLIC ./include ./src)

# FusionEngine transport of the 3stage grouping (src/trans_fe*.cpp). Without
# the SDK those files compile to stubs reporting GTC_FE_E_NOSDK, so the native
# GTC transport builds and links unchanged. The archive is linked here only, as
# COUPLER already does; no compile option is added to the targets that use gtc.
if (WITH_FE_SDK)
  target_include_directories(gtc PRIVATE ${FE_SDK_ROOT}/include)
  target_compile_definitions(gtc PRIVATE WITH_FE_SDK)
  target_link_libraries(gtc PUBLIC ${FE_SDK_ROOT}/lib/libfusionengine_data.a)
endif ()
