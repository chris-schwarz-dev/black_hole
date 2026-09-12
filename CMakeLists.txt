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
)

target_include_directories(black_hole PRIVATE src)

# Extended lambda support: the render kernel passes a device lambda into the
# generic rk4Step<> template.
target_compile_options(black_hole PRIVATE
  $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>
)

target_link_libraries(black_hole PRIVATE
  glfw
  OpenGL::GL
  CUDA::cudart
)
