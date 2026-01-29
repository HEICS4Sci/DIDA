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

# === 关键这一句：等价于 -lm ===
# TODO: libm可能有问题（kp）
target_link_libraries(perlin
  PRIVATE
    m
)