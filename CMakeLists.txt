cmake_minimum_required(VERSION 3.16)
project(mpa_solver
        VERSION 2.0.0
        DESCRIPTION "MPA universal two-mode kernel solver"
        LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ----- options -----
option(MPA_SOLVER_BUILD_WASM    "Build the WebAssembly bindings target"          OFF)
option(MPA_SOLVER_BUILD_TESTS   "Build the test suite"                           ON)
option(MPA_SOLVER_BUILD_EXAMPLES "Build the native examples"                     ON)
option(MPA_SOLVER_BUILD_PYTHON  "Build the Python bindings (requires pybind11)"  OFF)
option(MPA_SOLVER_OPENMP        "Parallelize ensemble loop via OpenMP"           ON)
option(MPA_SOLVER_SIMD          "Enable -msimd128 for WASM target"               ON)
option(MPA_SOLVER_WARNINGS_AS_ERRORS "Treat compiler warnings as errors"         OFF)

# When building for WASM, default tests off (Catch2's main needs a host runtime
# more carefully configured than v0 wants to spend on). Caller can flip on if
# they know what they're doing.
if(EMSCRIPTEN)
  set(MPA_SOLVER_BUILD_TESTS OFF CACHE BOOL "" FORCE)
  set(MPA_SOLVER_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
endif()

# ----- library -----
add_library(mpa_solver
  src/version.cpp
  src/kernel.cpp
  src/integrate_rk4.cpp
  src/integrate_em.cpp
  src/ensemble.cpp
  src/integrate_nmode.cpp
  src/observables.cpp
  src/linearization.cpp
)
target_include_directories(mpa_solver
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

# OpenMP ensemble parallel (native only; never under Emscripten for v2)
if(MPA_SOLVER_OPENMP AND NOT EMSCRIPTEN)
  find_package(OpenMP COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(mpa_solver PUBLIC OpenMP::OpenMP_CXX)
    target_compile_definitions(mpa_solver PUBLIC MPA_SOLVER_OPENMP=1)
  endif()
endif()

# ----- warnings -----
if(MSVC)
  target_compile_options(mpa_solver PRIVATE /W4)
  if(MPA_SOLVER_WARNINGS_AS_ERRORS)
    target_compile_options(mpa_solver PRIVATE /WX)
  endif()
else()
  target_compile_options(mpa_solver PRIVATE -Wall -Wextra -Wpedantic)
  if(MPA_SOLVER_WARNINGS_AS_ERRORS)
    target_compile_options(mpa_solver PRIVATE -Werror)
  endif()
endif()

# Reproducibility requires IEEE-754; never enable -ffast-math.
# Nothing to do here — just documenting intent.

# ----- subdirectories -----
if(MPA_SOLVER_BUILD_WASM)
  if(NOT EMSCRIPTEN)
    message(FATAL_ERROR "MPA_SOLVER_BUILD_WASM=ON requires the Emscripten toolchain (use emcmake).")
  endif()
  add_subdirectory(bindings/wasm)
endif()

if(MPA_SOLVER_BUILD_PYTHON)
  add_subdirectory(bindings/python)
endif()

if(MPA_SOLVER_BUILD_TESTS AND NOT EMSCRIPTEN)
  enable_testing()
  add_subdirectory(tests)
endif()

if(MPA_SOLVER_BUILD_EXAMPLES AND NOT EMSCRIPTEN)
  add_subdirectory(examples)
endif()
