cmake_minimum_required(VERSION 3.16)
project(photonmill LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Threads REQUIRED)

add_library(photonmill_core STATIC
  src/spectrum.cpp src/fresnel.cpp src/bsdf.cpp src/bvh.cpp src/geometry.cpp
  src/mesh.cpp src/camera.cpp src/light.cpp src/scene_parser.cpp src/integrator.cpp
  src/light_tracer.cpp src/render.cpp src/denoise.cpp src/png.cpp src/image.cpp)
target_include_directories(photonmill_core PUBLIC src)
target_link_libraries(photonmill_core PUBLIC Threads::Threads)
if(NOT MSVC)
  # Results must not depend on value-changing float flags, so -ffast-math is never used.
  target_compile_options(photonmill_core PRIVATE -Wall -Wextra -O3 -fno-math-errno)
endif()

add_executable(photonmill src/main.cpp)
target_link_libraries(photonmill PRIVATE photonmill_core)

enable_testing()
add_executable(photonmill_tests
  tests/main.cpp tests/test_spectrum.cpp tests/test_bsdf.cpp tests/test_geometry.cpp
  tests/test_render.cpp tests/test_io.cpp)
target_link_libraries(photonmill_tests PRIVATE photonmill_core)
target_compile_definitions(photonmill_tests PRIVATE PHOTONMILL_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
foreach(suite spectrum bsdf geometry render io)
  add_test(NAME ${suite} COMMAND photonmill_tests ${suite})
endforeach()
