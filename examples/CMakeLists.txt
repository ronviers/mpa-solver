add_executable(chit_sweep chit_sweep.cpp)
target_link_libraries(chit_sweep PRIVATE mpa_solver)

add_executable(bench_ensemble bench_ensemble.cpp)
target_link_libraries(bench_ensemble PRIVATE mpa_solver)
