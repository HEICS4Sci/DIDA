project(gtc LANGUAGES CXX Fortran)

set(gtc_files
  fortran/api_fortran.F90
  src/util.cpp
  src/grid.cpp
  src/trans.cpp
  src/trans_naive.cpp
  src/trans_2stage.cpp
  src/trans_mstage.cpp
)
add_library(gtc ${gtc_files})
target_compile_options(gtc PRIVATE -O3 -g -Wall -fPIC)
target_include_directories(gtc PUBLIC ./include ./src)
