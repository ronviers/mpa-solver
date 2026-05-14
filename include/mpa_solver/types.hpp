// include/mpa_solver/types.hpp
#pragma once
#include <cstdint>
#include <vector>

namespace mpa::solver {

enum class Closure {
  Lamb,         // v0: instantaneous saturation, G0_eff = G0 / (1 + rho_j/rho_sat)
  DynamicBath,  // v2: B(t) is a dynamical coordinate, G0_eff = G0 * B
  Caputo        // v2: non-Markovian cross-coupling via sum-of-exponentials
};

enum class SDEScheme {
  EulerMaruyama,
  Milstein   // additive noise -> identical to EM; API in place for v3 multiplicative noise
};

struct Parameters {
  // ----- v0 fields (unchanged for byte-identity) -----
  double G0_A      = 1.0;
  double G0_B      = 1.0;
  double L_A       = 1.0;
  double L_B       = 1.0;
  double gamma_AB  = -0.3;   // < 0 cooperative, > 0 competitive
  double rho_sat   = 1.0;
  double D_noise   = 0.0;
  Closure closure  = Closure::Lamb;
  std::uint64_t seed = 0;

  // ----- v2 additions (defaults preserve v0 byte-identity) -----

  // Non-reciprocal coupling. With reciprocal=true (default), gamma_BA is
  // treated as gamma_AB regardless of stored value; v0 callers see no change.
  double gamma_BA  = 0.0;
  bool   reciprocal = true;

  // SDE integration scheme. For additive noise (all v2 paths), Milstein and
  // EulerMaruyama produce byte-identical output. The selector is shipped now
  // so v3 multiplicative-noise work has the API in place. v0's integrate()
  // does not consult this field (its dispatch is closure+D_noise-driven).
  SDEScheme sde_scheme = SDEScheme::Milstein;

  // Dynamic-bath closure parameters (used iff closure == DynamicBath).
  double gamma_B = 10.0;
  double B_inf   = 1.0;
  // Per-mode pumping rate from the bath. For 2-mode entry points, the first
  // two entries are used; if empty, both modes default to 0.1.
  std::vector<double> kappa = {0.1, 0.1};

  // Caputo fractional-memory parameters (used iff closure == Caputo).
  double beta_mem  = 1.0;        // 1.0 == exponential memory == Lamb-equivalent
  double tau_c     = 1.0;
  std::size_t caputo_K = 8;      // number of sum-of-exponential auxiliary modes
};

struct State {
  double rho_A = 0.5;
  double rho_B = 0.5;
};

struct Trajectory {
  std::vector<double> t;
  std::vector<double> rho_A;
  std::vector<double> rho_B;
  // v2: count of positivity-clamp events during integration (informational).
  std::size_t clamp_events = 0;
};

// ===== N-mode kernel (v2) =====

struct NModeParameters {
  std::vector<double> G0;                            // size N
  std::vector<double> L;                             // size N
  std::vector<std::vector<double>> gamma;            // N x N (diagonal ignored)
  std::vector<double> rho_sat = {1.0};               // size N or size 1 (broadcasts)
  double D_noise = 0.0;
  Closure closure = Closure::Lamb;
  SDEScheme sde_scheme = SDEScheme::Milstein;
  std::uint64_t seed = 0;

  // DynamicBath
  double gamma_B = 10.0;
  double B_inf   = 1.0;
  std::vector<double> kappa;                         // size N (defaults to 0.1)

  // Caputo
  double beta_mem = 1.0;
  double tau_c    = 1.0;
  std::size_t caputo_K = 8;
};

struct NModeState {
  std::vector<double> rho;   // size N
  double bath = 1.0;         // for DynamicBath; ignored otherwise
};

struct NModeTrajectory {
  std::vector<double> t;
  // rho[i] is the time series of mode i. shape: N x n_samples.
  std::vector<std::vector<double>> rho;
  // Only populated under DynamicBath closure.
  std::vector<double> bath;
  std::size_t clamp_events = 0;
};

}  // namespace mpa::solver
