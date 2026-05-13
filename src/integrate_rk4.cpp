// src/integrate_rk4.cpp
//
// Deterministic RK4 integrator for the Lamb-closure two-mode kernel.
// Selected when params.D_noise == 0.0.

#include <cmath>
#include <cstddef>

#include "mpa_solver/integrate.hpp"
#include "mpa_solver/kernel.hpp"

namespace mpa::solver {

namespace detail {

static inline bool finite_pair(double a, double b) {
  return std::isfinite(a) && std::isfinite(b);
}

Trajectory integrate_rk4(State initial,
                         const Parameters& params,
                         double t_max,
                         double dt,
                         std::size_t sample_every) {
  Trajectory traj;
  if (!(dt > 0.0) || !(t_max > 0.0) || sample_every == 0) {
    return traj;
  }

  const std::size_t total_steps =
      static_cast<std::size_t>(std::floor(t_max / dt + 0.5));
  // +1 to include t=0; integer division to count emitted samples.
  const std::size_t expected_samples = total_steps / sample_every + 1;
  traj.t.reserve(expected_samples);
  traj.rho_A.reserve(expected_samples);
  traj.rho_B.reserve(expected_samples);

  double rho_A = initial.rho_A;
  double rho_B = initial.rho_B;
  double t = 0.0;

  // emit t=0
  traj.t.push_back(t);
  traj.rho_A.push_back(rho_A);
  traj.rho_B.push_back(rho_B);

  for (std::size_t step = 1; step <= total_steps; ++step) {
    const double k1A = drift_A_lamb(rho_A,                  rho_B,                  params);
    const double k1B = drift_B_lamb(rho_A,                  rho_B,                  params);
    const double k2A = drift_A_lamb(rho_A + 0.5 * dt * k1A, rho_B + 0.5 * dt * k1B, params);
    const double k2B = drift_B_lamb(rho_A + 0.5 * dt * k1A, rho_B + 0.5 * dt * k1B, params);
    const double k3A = drift_A_lamb(rho_A + 0.5 * dt * k2A, rho_B + 0.5 * dt * k2B, params);
    const double k3B = drift_B_lamb(rho_A + 0.5 * dt * k2A, rho_B + 0.5 * dt * k2B, params);
    const double k4A = drift_A_lamb(rho_A + dt * k3A,       rho_B + dt * k3B,       params);
    const double k4B = drift_B_lamb(rho_A + dt * k3A,       rho_B + dt * k3B,       params);

    const double new_A = rho_A + (dt / 6.0) * (k1A + 2.0 * k2A + 2.0 * k3A + k4A);
    const double new_B = rho_B + (dt / 6.0) * (k1B + 2.0 * k2B + 2.0 * k3B + k4B);

    if (!finite_pair(new_A, new_B)) {
      // Terminate at previous valid step.
      return traj;
    }

    rho_A = new_A;
    rho_B = new_B;
    t = static_cast<double>(step) * dt;

    if (step % sample_every == 0) {
      traj.t.push_back(t);
      traj.rho_A.push_back(rho_A);
      traj.rho_B.push_back(rho_B);
    }
  }

  return traj;
}

}  // namespace detail

}  // namespace mpa::solver
