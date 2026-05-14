// include/mpa_solver/observables.hpp
//
// gFDR observable family: correlator C(tau), response chi(tau), parametric
// (chi, Delta_C) locus, and the fitted invariants X_c, X_r, alpha_s, P_s, N_f
// that name the four regime signatures of cdv1 §gFDR.
//
// Pure functions consuming ensembles. No state; no I/O; no interpretation
// beyond the named cdv1 quantities. Any further classification ("this looks
// like a Hebbian lock") belongs in the consumer, not here.

#pragma once
#include <cstddef>
#include <string>
#include <vector>

#include "types.hpp"

namespace mpa::solver {

struct Correlator {
  std::vector<double> tau;
  std::vector<double> C_AA;   // <rho_A(t) rho_A(t+tau)> - <rho_A>^2, ensemble-and-time-averaged
  std::vector<double> C_BB;
  std::vector<double> C_AB;
  double mean_A = 0.0;
  double mean_B = 0.0;
};

Correlator correlator(const std::vector<Trajectory>& ensemble,
                      std::size_t equilibration_samples,
                      std::size_t n_tau);

struct Response {
  std::vector<double> tau;
  std::vector<double> chi_AA;
  std::vector<double> chi_BB;
  double perturbation_amplitude = 1e-3;
};

// Direct-perturbation response. Re-integrates the ensemble twice
// (unperturbed + perturbed with seed-matched RNGs) and returns the
// ensemble-averaged finite-difference response.
Response response_direct(State initial,
                         Parameters params,
                         double t_max,
                         double dt,
                         std::size_t equilibration_samples,
                         std::size_t n_tau,
                         std::size_t n_trajectories,
                         double perturbation_amplitude = 1e-3);

struct GFDRLocus {
  std::vector<double> tau;
  std::vector<double> delta_C;   // C_AA(0) - C_AA(tau)
  std::vector<double> chi;       // chi_AA(tau) matched index-for-index
};

GFDRLocus gfdr_locus(const Correlator& c, const Response& r);

struct GFDRInvariants {
  // X_c: late-tau chi / (C(0) - C(tau)) ~ 0 in the c-regime.
  double X_c = 0.0;
  // X_r: same ratio ~ 1 in the r-regime (equilibrium FDR).
  double X_r = 0.0;
  // alpha_s: slope of the late-tau (aging) segment in the s-regime.
  double alpha_s = 0.0;
  // P_s: plateau height C(tau->large) / C(0) in the s-regime.
  double P_s = 0.0;
  // N_f: fraction of tau window with chi < 0 (k_frust signature).
  double N_f = 0.0;
  std::string fitted_regime;
  double fit_confidence = 0.0;
};

GFDRInvariants fit_invariants(const GFDRLocus& locus);

}  // namespace mpa::solver
