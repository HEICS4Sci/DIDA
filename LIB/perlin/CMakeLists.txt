# ================================
# Source layout
# ================================
set(perlin_files
    ./src/perlin_sphere.c
    ./src/noise.c
)

add_library(perlin ${perlin_files})

target_compile_options(perlin PRIVATE
  -O3
  -g
  -Wall
  -fPIC
)

target_include_directories(perlin
  PUBLIC
  ./include
)
