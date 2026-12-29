cmake_minimum_required(VERSION 3.20)
project(ft8dec LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")
add_compile_options(-Wall -Wextra -Wno-unused-parameter)

add_library(ft8core STATIC
  src/ldpc.cpp src/dsp.cpp src/ft8.cpp src/Ft8Pack77.cpp src/Ft4Encode.cpp)
target_include_directories(ft8core PUBLIC src)
find_package(Threads REQUIRED)
target_link_libraries(ft8core PUBLIC Threads::Threads)

add_executable(ft8dec src/main.cpp)
target_link_libraries(ft8dec ft8core)

add_executable(unit_tests tests/unit.cpp)
target_link_libraries(unit_tests ft8core)
