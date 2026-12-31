cmake_minimum_required(VERSION 3.20)
if(NOT DEFINED CMAKE_MSVC_RUNTIME_LIBRARY)   # Windows: one program file, no runtime to install
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
endif()
project(ft8dec LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
if(MSVC)
  set(CMAKE_CXX_FLAGS_RELEASE "/O2 /DNDEBUG")
  add_compile_options(/W3 /utf-8 /wd4244 /wd4267 /wd4305)   # narrowing that is meant
  add_compile_definitions(_USE_MATH_DEFINES NOMINMAX _CRT_SECURE_NO_WARNINGS)
else()
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")
  add_compile_options(-Wall -Wextra -Wno-unused-parameter)
endif()
# Complex multiplies as plain arithmetic, not the NaN-recovering library call (__mulsc3): the values are never NaN or
# infinite, the results are the same bits, and the decoder is faster
include(CheckCXXCompilerFlag)
check_cxx_compiler_flag(-fcx-limited-range HAVE_CX_LIMITED_RANGE)
if(HAVE_CX_LIMITED_RANGE)
  add_compile_options(-fcx-limited-range)
endif()

add_library(ft8core STATIC
  src/ldpc.cpp src/dsp.cpp src/ft8.cpp src/ft4.cpp src/Ft8Pack77.cpp src/Ft4Encode.cpp)
target_include_directories(ft8core PUBLIC src)
find_package(Threads REQUIRED)
target_link_libraries(ft8core PUBLIC Threads::Threads)

execute_process(COMMAND git describe --always --dirty WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
                OUTPUT_VARIABLE FT8DEC_GIT OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
add_executable(ft8dec src/main.cpp)
target_compile_definitions(ft8dec PRIVATE FT8DEC_VERSION="0.1-${FT8DEC_GIT}")
target_link_libraries(ft8dec ft8core)

add_executable(unit_tests tests/unit.cpp)
target_link_libraries(unit_tests ft8core)
