# C++ vs the book's worked numbers and defining identities.
add_executable(mrm_cpp_vs_book_test cpp_vs_book_test.cc)
target_link_libraries(mrm_cpp_vs_book_test
                      PRIVATE mrm GTest::gtest_main cpp4q_warnings)
gtest_discover_tests(mrm_cpp_vs_book_test DISCOVERY_TIMEOUT 30)

# C++ vs the independent Python reference on shared fixtures
# (regenerate with the mrm_fixtures target).
add_executable(mrm_cpp_vs_python_test cpp_vs_python_test.cc)
target_link_libraries(mrm_cpp_vs_python_test
                      PRIVATE mrm GTest::gtest_main cpp4q_warnings)
target_compile_definitions(
  mrm_cpp_vs_python_test
  PRIVATE MRM_FIXTURE_FILE="${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reference.txt")
gtest_discover_tests(mrm_cpp_vs_python_test DISCOVERY_TIMEOUT 30)

# Python reference vs the book (needs numpy, scipy and pytest).
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy, scipy, pytest"
                  RESULT_VARIABLE mrm_py_deps OUTPUT_QUIET ERROR_QUIET)
  if(mrm_py_deps EQUAL 0)
    add_test(NAME mrm_python_vs_book
             COMMAND ${Python3_EXECUTABLE} -m pytest -q -p no:cacheprovider
                     ${MRM_ROOT}/python/tests)
    add_custom_target(
      mrm_fixtures
      COMMAND ${Python3_EXECUTABLE} -I ${MRM_ROOT}/python/gen_fixtures.py
              ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reference.txt
      COMMENT "Regenerating C++-vs-Python fixtures")
  else()
    message(STATUS "mrm: numpy/scipy/pytest not found: Python suite skipped")
  endif()
endif()
