// src/integrate_em.cpp
//
// Euler-Maruyama integrator for the stochastic Lamb-closure two-mode kernel.
// Selected when params.D_noise > 0.0.
//
//   dρ_A = drift_A · dt + σ · √dt · ξ_A
//   dρ_B = drift_B · dt + σ · √dt · ξ_B
//   σ    = √(2·D_noise)
//
// Positivity guard: clamp to ρ_min = 1e-12 if a step would push rho below
// floor (framework forbids ρ < 0 — it's an occupation density).

#include <cmath>
#include <cstddef>

#include "mpa_solver/integrate.hpp"
#include "mpa_solver/kernel.hpp"
#include "mpa_solver/stochastics.hpp"

namespace mpa::solver {

namespace detail {

static inline bool finite_pair(double a, double b) {
  return std::isfinite(a) && std::isfinite(b);
}

constexpr double RHO_MIN = 1e-12;

Trajectory integrate_em(State initial,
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
  const std::size_t expected_samples = total_steps / sample_every + 1;
  traj.t.reserve(expected_samples);
  traj.rho_A.reserve(expected_samples);
  traj.rho_B.reserve(expected_samples);

  double rho_A = initial.rho_A;
  double rho_B = initial.rho_B;
  double t = 0.0;

  traj.t.push_back(t);
  traj.rho_A.push_back(rho_A);
  traj.rho_B.push_back(rho_B);

  BoxMuller rng(params.seed);
  const double sigma = std::sqrt(2.0 * params.D_noise);
  const double sqrt_dt = std::sqrt(dt);

  for (std::size_t step = 1; step <= total_steps; ++step) {
    const double dA = drift_A_lamb(rho_A, rho_B, params);
    const double dB = drift_B_lamb(rho_A, rho_B, params);
    const double xiA = rng.next_normal();
    const double xiB = rng.next_normal();

    double new_A = rho_A + dA * dt + sigma * sqrt_dt * xiA;
    double new_B = rho_B + dB * dt + sigma * sqrt_dt * xiB;

    if (!finite_pair(new_A, new_B)) {
      return traj;
    }

    if (new_A < RHO_MIN) new_A = RHO_MIN;
    if (new_B < RHO_MIN) new_B = RHO_MIN;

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

// Public entry point — dispatches to deterministic or stochastic kernel.
namespace detail {
Trajectory integrate_rk4(State, const Parameters&, double, double, std::size_t);
Trajectory integrate_em (State, const Parameters&, double, double, std::size_t);
}

Trajectory integrate(State initial,
                     Parameters params,
                     double t_max,
                     double dt,
                     std::size_t sample_every) {
  if (params.D_noise == 0.0) {
    return detail::integrate_rk4(initial, params, t_max, dt, sample_every);
  }
  return detail::integrate_em(initial, params, t_max, dt, sample_every);
}

}  // namespace mpa::solver
