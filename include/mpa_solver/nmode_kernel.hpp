// include/mpa_solver/nmode_kernel.hpp  (internal)
//
// N-mode kernel helpers. The drift here is the universal form
//   dot_rho_i = (G0_i^eff - L_i) * rho_i - sum_{j != i} gamma_{ij} * rho_i * rho_j
//
// Closure-dependent terms:
//   - Lamb        : G0_i^eff = G0_i / (1 + sum_{j != i} rho_j / rho_sat_i)
//   - DynamicBath : G0_i^eff = G0_i * B(t)         (B integrated as aux state)
//   - Caputo      : memory kernel via sum-of-exponentials aux modes M_{ij,k}
//
// All functions here are header-inline so the hot path inlines through every
// integrator translation unit.

#pragma once
#include <cmath>
#include <cstddef>
#include <vector>

#include "types.hpp"

namespace mpa::solver::detail {

inline double rho_sat_at(const NModeParameters& p, std::size_t i) {
  // size-1 rho_sat broadcasts to every mode.
  return (p.rho_sat.size() == 1) ? p.rho_sat[0] : p.rho_sat[i];
}

inline double kappa_at(const NModeParameters& p, std::size_t i) {
  if (p.kappa.empty()) return 0.1;
  return (p.kappa.size() == 1) ? p.kappa[0] : p.kappa[i];
}

// Effective gain under Lamb closure for mode i.
inline double lamb_g_eff(const NModeParameters& p,
                        const std::vector<double>& rho,
                        std::size_t i) {
  const std::size_t N = rho.size();
  double sat = 0.0;
  for (std::size_t j = 0; j < N; ++j) {
    if (j == i) continue;
    sat += rho[j] / rho_sat_at(p, i);
  }
  return p.G0[i] / (1.0 + sat);
}

// Drift for the N-mode kernel. `g_eff_i` is the closure-dependent effective
// gain; the bilinear cross-term is the same across closures.
//
// `mem_term_i` is the (precomputed) sum_{j != i} (Caputo memory contribution)
// — zero for Lamb and DynamicBath.
inline double nmode_drift(const NModeParameters& p,
                          const std::vector<double>& rho,
                          std::size_t i,
                          double g_eff_i,
                          double mem_term_i) {
  const std::size_t N = rho.size();
  double cross = 0.0;
  for (std::size_t j = 0; j < N; ++j) {
    if (j == i) continue;
    cross += p.gamma[i][j] * rho[i] * rho[j];
  }
  return (g_eff_i - p.L[i]) * rho[i] - cross - mem_term_i;
}

// Bath dB/dt = gamma_B * (B_inf - B) - sum_i kappa_i * rho_i * B
inline double bath_drift(const NModeParameters& p,
                         const std::vector<double>& rho,
                         double B) {
  double sink = 0.0;
  for (std::size_t i = 0; i < rho.size(); ++i) {
    sink += kappa_at(p, i) * rho[i];
  }
  return p.gamma_B * (p.B_inf - B) - sink * B;
}

}  // namespace mpa::solver::detail
