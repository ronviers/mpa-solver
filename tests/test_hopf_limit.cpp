// tests/test_hopf_limit.cpp
//
// Cooperative coexistence (gamma_AB < 0): both modes settle to a stable
// fixed point at u* > 0. With symmetric params (G0_A = G0_B = G0,
// L_A = L_B = L) and a symmetric initial condition rho_A(0) = rho_B(0),
// the system reduces to a single ODE and the fixed point obeys
//   G0 / (1 + u*/rho_sat) - L = gamma_AB * u*
//
// For G0=1.2, L=1.0, rho_sat=1.0, gamma_AB=-0.3 this is
//   1.2/(1+u) - 1 = -0.3*u
// =>  0.3*u^2 - 0.7*u + 0.2 = 0
// =>  u* = 1/3 (stable) or u* = 2 (unstable)

#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

TEST_CASE("Cooperative fixed-point: gamma_AB < 0", "[analytical][rk4]") {
  Parameters p;
  p.G0_A      = 1.2;
  p.G0_B      = 1.2;
  p.L_A       = 1.0;
  p.L_B       = 1.0;
  p.gamma_AB  = -0.3;
  p.rho_sat   = 1.0;
  p.D_noise   = 0.0;
  p.closure   = Closure::Lamb;

  State s0;
  s0.rho_A = 0.5;
  s0.rho_B = 0.5;

  const double dt = 0.001;
  // Convergence rate near the stable fixed point u*=1/3 is ~exp(-0.125 t).
  // t_max=200 puts the residual well below the 1e-8 drift tolerance below.
  const double t_max = 200.0;
  Trajectory traj = integrate(s0, p, t_max, dt, 10);

  REQUIRE(traj.t.size() > 100);

  // Late-time values should both be near u* = 1/3
  const double u_star = 1.0 / 3.0;
  const double final_A = traj.rho_A.back();
  const double final_B = traj.rho_B.back();

  REQUIRE(final_A > 0.0);
  REQUIRE(final_B > 0.0);
  REQUIRE(std::abs(final_A - u_star) < 1e-5);
  REQUIRE(std::abs(final_B - u_star) < 1e-5);
  REQUIRE(std::abs(final_A - final_B) < 1e-10);  // symmetric

  // Algebraic check: drift should be ~zero at the converged point
  const double drift_check_A =
      (p.G0_A / (1.0 + final_B / p.rho_sat) - p.L_A) * final_A
      - p.gamma_AB * final_A * final_B;
  REQUIRE(std::abs(drift_check_A) < 1e-8);
}
