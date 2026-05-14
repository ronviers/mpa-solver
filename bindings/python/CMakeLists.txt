# bindings/python/CMakeLists.txt
# Built only when MPA_SOLVER_BUILD_PYTHON=ON. pybind11 is pulled via FetchContent.

include(FetchContent)
FetchContent_Declare(
  pybind11
  GIT_REPOSITORY https://github.com/pybind/pybind11.git
  GIT_TAG v2.13.6
)
FetchContent_MakeAvailable(pybind11)

pybind11_add_module(mpa_solver_py glue.cpp)
target_link_libraries(mpa_solver_py PRIVATE mpa_solver)
set_target_properties(mpa_solver_py PROPERTIES OUTPUT_NAME "mpa_solver")

# scikit-build-core needs the target to be `install()`-ed so it ends up in
# the wheel.
install(TARGETS mpa_solver_py LIBRARY DESTINATION . RUNTIME DESTINATION .)
