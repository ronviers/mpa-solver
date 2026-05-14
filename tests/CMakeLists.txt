include(FetchContent)

FetchContent_Declare(
  Catch2
  GIT_REPOSITORY https://github.com/catchorg/Catch2.git
  GIT_TAG v3.5.4
)
FetchContent_MakeAvailable(Catch2)

list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
include(Catch)

function(mpa_add_test name)
  add_executable(${name} ${name}.cpp)
  target_link_libraries(${name} PRIVATE mpa_solver Catch2::Catch2WithMain)
  target_compile_definitions(${name} PRIVATE
    MPA_SOLVER_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
  )
  catch_discover_tests(${name})
endfunction()

# v0 tests
mpa_add_test(test_pure_exp)
mpa_add_test(test_logistic)
mpa_add_test(test_hopf_limit)
mpa_add_test(test_reproducibility)
mpa_add_test(test_ensemble_smoke)

# v2 tests
mpa_add_test(test_v0_backward_compat)
mpa_add_test(test_n_mode_reduces_to_2)
mpa_add_test(test_dynamic_bath_lamb_limit)
mpa_add_test(test_caputo_markov_limit)
mpa_add_test(test_non_reciprocal_limit_cycle)
mpa_add_test(test_linearize_Q)
mpa_add_test(test_gfdr_regimes)
mpa_add_test(test_milstein_em_agreement)
mpa_add_test(test_reproducibility_v2)
