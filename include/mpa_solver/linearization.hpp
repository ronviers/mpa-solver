// include/mpa_solver/linearization.hpp
//
// Numerical Jacobian + eigendecomposition at a 2-mode state. Reports the
// named cdv1 stability invariants: omega_RO, gamma_RO, zeta, Q.
//
// v2 ships the 2-mode (State) entry point. An N-mode linearizer is a v3
// add (it needs a small in-tree QR; not required for the current falsifier).

#pragma once
#include <complex>
#include <vector>

#include "types.hpp"

namespace mpa::solver {

struct Spectrum {
  // Eigenvalues of the Jacobian at `state`. For 2-mode this is always size 2.
  std::vector<std::complex<double>> eigenvalues;
  // Damping coefficient zeta of the dominant complex-conjugate pair.
  // < 1 underdamped (c), = 1 critical (s-edge), > 1 overdamped (r).
  double zeta = 0.0;
  // Relaxation-oscillation frequency omega_RO (rad/time).
  double omega_RO = 0.0;
  // Decay rate gamma_RO (1/time).
  double gamma_RO = 0.0;
  // Headroom Q = omega_RO / (2 * gamma_RO).
  double Q = 0.0;
};

Spectrum linearize(State state, Parameters params, double h = 1e-6);

}  // namespace mpa::solver
