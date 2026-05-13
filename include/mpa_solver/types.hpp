// include/mpa_solver/types.hpp
#pragma once
#include <cstdint>
#include <vector>

namespace mpa::solver {

enum class Closure { Lamb };  // v0.1 adds DynamicBath; v0.2 adds Caputo

struct Parameters {
  double G0_A      = 1.0;
  double G0_B      = 1.0;
  double L_A       = 1.0;
  double L_B       = 1.0;
  double gamma_AB  = -0.3;   // < 0 cooperative, > 0 competitive
  double rho_sat   = 1.0;    // Lamb saturation
  double D_noise   = 0.0;    // 0 = deterministic
  Closure closure  = Closure::Lamb;
  std::uint64_t seed = 0;    // for stochastic runs; ignored when D_noise == 0
};

struct State {
  double rho_A = 0.5;
  double rho_B = 0.5;
};

struct Trajectory {
  std::vector<double> t;
  std::vector<double> rho_A;
  std::vector<double> rho_B;
};

}  // namespace mpa::solver
