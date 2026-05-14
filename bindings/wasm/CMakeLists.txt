# bindings/wasm/CMakeLists.txt
# Built only when MPA_SOLVER_BUILD_WASM=ON under the Emscripten toolchain.

if(NOT EMSCRIPTEN)
  message(FATAL_ERROR "bindings/wasm requires Emscripten (use emcmake).")
endif()

add_executable(mpa_solver_wasm glue.cpp)
set_target_properties(mpa_solver_wasm PROPERTIES OUTPUT_NAME "mpa_solver")
target_link_libraries(mpa_solver_wasm PRIVATE mpa_solver)

# Emscripten link flags per the handoff §5.3 + v2 §5.
target_link_options(mpa_solver_wasm PRIVATE
  "-O3"
  "-sWASM=1"
  "-sMODULARIZE=1"
  "-sEXPORT_ES6=1"
  "-sENVIRONMENT=web,worker"
  "-sALLOW_MEMORY_GROWTH=1"
  "-sEXPORT_NAME=createMpaSolverModule"
  "--bind"
)
target_compile_options(mpa_solver_wasm PRIVATE -O3)

# v2: optional SIMD128 for the hot RK4/EM path.
if(MPA_SOLVER_SIMD)
  target_compile_options(mpa_solver_wasm PRIVATE -msimd128)
  target_link_options(mpa_solver_wasm PRIVATE    -msimd128)
endif()

# Copy the JS wrapper alongside the build artifacts so the example can pick it
# up without extra path tracking.
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/wrapper.js
               ${CMAKE_CURRENT_BINARY_DIR}/wrapper.js
               COPYONLY)
