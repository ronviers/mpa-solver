add_executable(chit_sweep chit_sweep.cpp)
target_link_libraries(chit_sweep PRIVATE mpa_solver)

add_executable(bench_ensemble bench_ensemble.cpp)
target_link_libraries(bench_ensemble PRIVATE mpa_solver)

add_executable(bench_openmp bench_openmp.cpp)
target_link_libraries(bench_openmp PRIVATE mpa_solver)

# One-shot fixture dumper; not installed, not run by ctest. Invoked manually
# to (re)generate tests/fixtures/v0_reference_traj.json.
add_executable(dump_v0_reference ${CMAKE_SOURCE_DIR}/tests/fixtures/dump_v0_reference.cpp)
target_link_libraries(dump_v0_reference PRIVATE mpa_solver)
