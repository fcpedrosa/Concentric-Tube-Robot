add_executable(ctr_benchmarks bench_ctr.cpp)
target_link_libraries(ctr_benchmarks PRIVATE ctr::kinematics)
ctr_apply_project_settings(ctr_benchmarks)
# Reuses the reference robot of the test suite.
target_include_directories(ctr_benchmarks PRIVATE ${PROJECT_SOURCE_DIR}/tests/support)
