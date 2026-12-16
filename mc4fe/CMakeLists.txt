cmake_minimum_required(VERSION 3.25)
project(mc4fe VERSION 0.1.0 LANGUAGES CXX
        DESCRIPTION "C++23 companion to Glasserman, Monte Carlo Methods in Financial Engineering")

# Works standalone (this folder as the source dir) or as part of the cpp4q root build.
set(MC4FE_TOP_LEVEL ${PROJECT_IS_TOP_LEVEL})

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# MC4FE needs <print> and <expected> (GCC 14+, or Clang with a recent libc++/libstdc++).
include(CheckCXXSourceCompiles)
set(CMAKE_REQUIRED_FLAGS "-std=c++23")
check_cxx_source_compiles("#include <print>\n#include <expected>\nint main(){std::println(\"x\");}" MC4FE_HAS_CXX23_PRINT)
unset(CMAKE_REQUIRED_FLAGS)
if(NOT MC4FE_HAS_CXX23_PRINT)
  if(MC4FE_TOP_LEVEL)
    message(FATAL_ERROR "mc4fe needs a C++23 standard library with <print> (e.g. g++-14)")
  endif()
  message(WARNING "mc4fe skipped: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION} has no C++23 <print>; configure with -DCMAKE_CXX_COMPILER=g++-14")
  return()
endif()

if(DEFINED CPP4Q_BUILD_TESTS)
  set(_mc4fe_tests_default ${CPP4Q_BUILD_TESTS})
else()
  set(_mc4fe_tests_default ON)
endif()
option(MC4FE_BUILD_EXAMPLES "Build chapter examples" ON)
option(MC4FE_BUILD_TESTS "Build tests" ${_mc4fe_tests_default})
option(MC4FE_NATIVE "Compile with -march=native" OFF)
option(MC4FE_SANITIZE "Build with address/undefined sanitizers" OFF)

find_package(Threads REQUIRED)

add_library(mc4fe INTERFACE)
add_library(mc4fe::mc4fe ALIAS mc4fe)
target_include_directories(mc4fe INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_compile_features(mc4fe INTERFACE cxx_std_23)
target_link_libraries(mc4fe INTERFACE Threads::Threads)

add_library(mc4fe_warnings INTERFACE)
target_compile_options(mc4fe_warnings INTERFACE -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wno-sign-conversion)
if(MC4FE_NATIVE)
  target_compile_options(mc4fe_warnings INTERFACE -march=native)
endif()
if(MC4FE_SANITIZE)
  target_compile_options(mc4fe_warnings INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(mc4fe_warnings INTERFACE -fsanitize=address,undefined)
endif()

if(MC4FE_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()
if(MC4FE_BUILD_TESTS)
  enable_testing()  # in the root build, ctest from the build root also runs these
  add_subdirectory(tests)
endif()

include(GNUInstallDirs)
install(DIRECTORY include/mc4fe DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(TARGETS mc4fe EXPORT mc4feTargets)
install(EXPORT mc4feTargets NAMESPACE mc4fe:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/mc4fe)
