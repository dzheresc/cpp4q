# Book 6: "Market Risk Management: Measurement, portfolio decisions and risk
# controls with Python" (handbook, December 2026), ported to C++23.
# A header-only library (one folder per book module) + two demos, GoogleTest
# suites against the book and against an independent Python reference, and
# Google Benchmark timings.
#
# This book needs C++23 (std::expected, multidimensional operator[],
# views::zip, ranges::fold_left); the standard is raised per target so the
# other books stay on C++20. Clang needs libc++ or Clang 19+: libstdc++ 13
# hides std::expected from Clang 18.

set(MRM_ROOT "${CMAKE_CURRENT_SOURCE_DIR}")

add_library(mrm INTERFACE)
target_include_directories(mrm INTERFACE "${MRM_ROOT}")
target_compile_features(mrm INTERFACE cxx_std_23)

foreach(module m4_portfolio_risk m5_backtesting_stress)
  add_executable(mrm_${module}_demo ${module}/main.cc)
  target_link_libraries(mrm_${module}_demo PRIVATE mrm cpp4q_warnings)
endforeach()

if(CPP4Q_BUILD_TESTS)
  add_subdirectory(tests)
endif()
if(CPP4Q_BUILD_BENCHMARKS)
  add_subdirectory(bench)
endif()
