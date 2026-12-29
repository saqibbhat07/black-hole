cmake_minimum_required(VERSION 3.16)
project(black_hole LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()
if(NOT MSVC)
  add_compile_options(-Wall -Wextra -Wpedantic)
  # Lets the compiler take several square roots at once. Nothing uses errno.
  add_compile_options(-fno-math-errno)
endif()

find_package(Threads REQUIRED)
add_library(core src/geodesic.cpp src/disc.cpp src/sky.cpp src/render.cpp src/options.cpp src/png.cpp)
target_include_directories(core PUBLIC include)
target_link_libraries(core PUBLIC Threads::Threads)

add_executable(blackhole app/main.cpp)
target_link_libraries(blackhole PRIVATE core)

add_executable(benchmark app/benchmark.cpp)
target_link_libraries(benchmark PRIVATE core)

enable_testing()
add_executable(unit_tests tests/tests.cpp)
target_link_libraries(unit_tests PRIVATE core)
foreach(name capture_limit spinning_capture_limit conserved_quantities innermost_orbits
             weak_bending photon_sphere separate_lanes shadow_size heat_far_away heat_conservation
             redshift blackbody disc_asymmetry points_along_step
             gas_depth gas_step_size edge_on progress_reports presets option_errors png_format)
  add_test(NAME ${name} COMMAND unit_tests ${name})
endforeach()
