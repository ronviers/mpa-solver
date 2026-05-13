// tests/test_logistic.cpp
//
// Logistic-limit check. The Lamb kernel has no self-saturation term, so the
// cleanest analytical logistic comes from the symmetric reduction:
//   - identical params for A and B
//   - identical initial conditions
//   - rho_sat very large (suppresses cross-gain renormalization)
// Under these conditions rho_A(t) = rho_B(t) = u(t), and u obeys
//   du/dt = (G0 - L) * u - gamma_AB * u^2
// which is logistic with r = G0 - L and carrying capacity K = r / gamma_AB.
//
// Analytical solution: u(t) = K / (1 + (K/u_0 - 1) * exp(-r * t))

#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

TEST_CASE("Logistic limit: symmetric reduction, gamma_AB > 0", "[analytical][rk4]") {
  Parameters p;
  p.G0_A      = 1.5;
  p.G0_B      = 1.5;
  p.L_A       = 1.0;
  p.L_B       = 1.0;
  p.gamma_AB  = 0.5;     // > 0 competitive: drives logistic saturation
  p.rho_sat   = 1.0e12;  // suppress Lamb cross-saturation
  p.D_noise   = 0.0;
  p.closure   = Closure::Lamb;

  const double r = p.G0_A - p.L_A;  // 0.5
  const double K = r / p.gamma_AB;  // 1.0
  REQUIRE(r > 0.0);
  REQUIRE(K > 0.0);

  State s0;
  s0.rho_A = 0.05;
  s0.rho_B = 0.05;

  const double dt = 0.001;
  const double t_max = 20.0;
  Trajectory traj = integrate(s0, p, t_max, dt, 1);

  REQUIRE(traj.t.size() > 1000);

  const double u0 = s0.rho_A;
  for (std::size_t i = 0; i < traj.t.size(); ++i) {
    const double t = traj.t[i];
    const double u_analytical = K / (1.0 + (K / u0 - 1.0) * std::exp(-r * t));
    const double rel_A = std::abs(traj.rho_A[i] - u_analytical) / u_analytical;
    const double rel_B = std::abs(traj.rho_B[i] - u_analytical) / u_analytical;
    REQUIRE(rel_A < 1e-3);
    REQUIRE(rel_B < 1e-3);
  }

  // sanity: late-time should be within 0.1% of carrying capacity
  REQUIRE(std::abs(traj.rho_A.back() - K) / K < 1e-3);
}
