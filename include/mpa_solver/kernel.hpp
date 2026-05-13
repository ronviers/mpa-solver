// include/mpa_solver/kernel.hpp  (internal)
#pragma once
#include "types.hpp"

namespace mpa::solver::detail {

// Lamb-closure drift right-hand sides.
// drift_A = (G0_A / (1 + rho_B / rho_sat) - L_A) * rho_A - gamma_AB * rho_A * rho_B
// drift_B = (G0_B / (1 + rho_A / rho_sat) - L_B) * rho_B - gamma_AB * rho_A * rho_B
inline double drift_A_lamb(double rho_A, double rho_B, const Parameters& p) {
  const double g_eff = p.G0_A / (1.0 + rho_B / p.rho_sat);
  return (g_eff - p.L_A) * rho_A - p.gamma_AB * rho_A * rho_B;
}

inline double drift_B_lamb(double rho_A, double rho_B, const Parameters& p) {
  const double g_eff = p.G0_B / (1.0 + rho_A / p.rho_sat);
  return (g_eff - p.L_B) * rho_B - p.gamma_AB * rho_A * rho_B;
}

}  // namespace mpa::solver::detail
