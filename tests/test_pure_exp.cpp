// tests/test_pure_exp.cpp
//
// Analytical exponential: gamma_AB = 0 disables the bilinear coupling, and a
// very large rho_sat suppresses the Lamb cross-gain renormalization. Each
// mode evolves as rho(t) = rho_0 * exp((G0 - L) * t).

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <cmath>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

TEST_CASE("Pure-exponential limit: gamma=0, rho_sat large", "[analytical][rk4]") {
  Parameters p;
  p.G0_A      = 1.5;
  p.L_A       = 1.0;   // r_A = +0.5 (growth)
  p.G0_B      = 0.5;
  p.L_B       = 1.0;   // r_B = -0.5 (decay)
  p.gamma_AB  = 0.0;
  p.rho_sat   = 1.0e12;  // suppress cross-saturation -> modes effectively decouple
  p.D_noise   = 0.0;
  p.closure   = Closure::Lamb;

  State s0;
  s0.rho_A = 0.4;
  s0.rho_B = 0.7;

  const double dt = 0.001;
  const double t_max = 5.0;
  Trajectory traj = integrate(s0, p, t_max, dt, 1);

  REQUIRE(traj.t.size() == traj.rho_A.size());
  REQUIRE(traj.t.size() == traj.rho_B.size());
  REQUIRE(traj.t.size() > 1000);

  for (std::size_t i = 0; i < traj.t.size(); ++i) {
    const double t = traj.t[i];
    const double expected_A = s0.rho_A * std::exp((p.G0_A - p.L_A) * t);
    const double expected_B = s0.rho_B * std::exp((p.G0_B - p.L_B) * t);
    const double rel_A = std::abs(traj.rho_A[i] - expected_A) / expected_A;
    const double rel_B = std::abs(traj.rho_B[i] - expected_B) / expected_B;
    REQUIRE(rel_A < 1e-4);
    REQUIRE(rel_B < 1e-4);
  }
}
