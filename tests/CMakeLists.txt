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
  catch_discover_tests(${name})
endfunction()

mpa_add_test(test_pure_exp)
mpa_add_test(test_logistic)
mpa_add_test(test_hopf_limit)
mpa_add_test(test_reproducibility)
mpa_add_test(test_ensemble_smoke)
