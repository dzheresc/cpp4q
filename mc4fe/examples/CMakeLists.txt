set(MC4FE_EXAMPLES ch01_foundations ch02_random_numbers ch03_sample_paths ch04_variance_reduction ch05_quasi_monte_carlo
    ch06_discretization ch07_greeks ch08_american ch09_risk)
add_custom_target(mc4fe_examples)
foreach(e IN LISTS MC4FE_EXAMPLES)
  add_executable(mc4fe_${e} ${e}.cpp)
  target_link_libraries(mc4fe_${e} PRIVATE mc4fe::mc4fe mc4fe_warnings)
  add_dependencies(mc4fe_examples mc4fe_${e})
  install(TARGETS mc4fe_${e} RUNTIME DESTINATION bin)
endforeach()
