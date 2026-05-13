// include/mpa_solver/version.hpp
#pragma once

namespace mpa::solver {

constexpr int  MPA_SOLVER_VERSION_MAJOR = 0;
constexpr int  MPA_SOLVER_VERSION_MINOR = 0;
constexpr int  MPA_SOLVER_VERSION_PATCH = 1;
constexpr const char* MPA_SOLVER_VERSION_STRING = "0.0.1";

const char* version_string();

}  // namespace mpa::solver
