add_executable(mrm_bench bench_risk.cc)
target_link_libraries(mrm_bench PRIVATE mrm benchmark::benchmark_main)
