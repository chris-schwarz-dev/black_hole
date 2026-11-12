cmake_minimum_required(VERSION 3.24)
project(black_hole LANGUAGES CXX CUDA)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CUDA_STANDARD 17)
set(CMAKE_CUDA_STANDARD_REQUIRED ON)

# RTX 3050 (Ti) is Ampere, compute capability 8.6. Override with
# -DCMAKE_CUDA_ARCHITECTURES=... if building for different hardware.
if(NOT CMAKE_CUDA_ARCHITECTURES)
  set(CMAKE_CUDA_ARCHITECTURES 86)
endif()

find_package(OpenGL REQUIRED)
find_package(glfw3 3.3 REQUIRED)
find_package(CUDAToolkit REQUIRED)

add_executable(black_hole
  src/app/main.cpp
  src/display/window.cpp
  src/render/raytracer.cu
  src/render/sky_texture.cpp
)

target_include_directories(black_hole PRIVATE src)

# Optional runtime assets (the NASA Milky Way texture, tools/fetch_milkyway.py)
# are looked up here by default; BH_SKY_TEXTURE overrides at runtime.
target_compile_definitions(black_hole PRIVATE BH_ASSETS_DIR="${CMAKE_SOURCE_DIR}/assets")

# --extended-lambda: the render kernel passes a device lambda into the
# generic rk4Step<>/rkf45Step<> templates.
# --expt-relaxed-constexpr: those same templates are __host__ __device__ (so
# they're usable from either side), but host-only call sites (e.g. planet
# orbit integration on the CPU, scene/planet.hpp) pass a host-only lambda --
# without this flag nvcc warns about the *unused* device instantiation of
# that combination, which never actually runs.
target_compile_options(black_hole PRIVATE
  $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda --expt-relaxed-constexpr>
)

target_link_libraries(black_hole PRIVATE
  glfw
  OpenGL::GL
  CUDA::cudart
)
