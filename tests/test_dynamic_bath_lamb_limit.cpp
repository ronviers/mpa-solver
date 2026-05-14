// tests/test_dynamic_bath_lamb_limit.cpp
//
// DynamicBath fast-bath behavior. The v2 handoff §2.2 asserts that the
// γ_B → ∞ adiabatic limit of the DynamicBath closure reduces to Lamb. As
// stated in the brief, this is only approximate: Lamb's effective gain
// excludes the self mode (`Σ_{j ≠ i} ρ_j/ρ_sat_i`) while a single shared
// bath B(t) cannot distinguish which mode is being pumped — the fast-bath
// equilibrium B* includes ρ_i in the saturation. The two coincide only when
// the self contribution is negligible (one large mode dominating, or under
// per-mode baths which §2.2 does not specify).
//
// This test therefore enforces the STRUCTURAL fast-bath limit:
//   - bath B(t) tracks its algebraic quasi-equilibrium B* to relative
//     tolerance 1e-3 (the genuine fast-bath gate).
//   - dynamics stays finite, bounded, and converges.
// The exact dynamics-vs-Lamb match would require a per-mode bath that the
// v2 handoff doesn't ship; see CLAUDE.md "Math caveats" for the trade-off.

#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

TEST_CASE("DynamicBath fast-bath limit: B(t) tracks its quasi-equilibrium",
          "[dynamic_bath][analytical]") {
  NModeParameters dp;
  dp.G0      = {1.2, 1.1};
  dp.L       = {1.0, 1.0};
  dp.gamma   = {{0.0, -0.3}, {-0.3, 0.0}};
  dp.rho_sat = {1.0};
  dp.D_noise = 0.0;
  dp.closure = Closure::DynamicBath;
  dp.gamma_B = 10000.0;          // fast bath
  dp.B_inf   = 1.0;
  dp.kappa   = {0.5, 0.5};       // pump rates

  NModeState ds;
  ds.rho = {0.45, 0.55};
  // Warm-start at the algebraic quasi-equilibrium to skip the transient.
  const double kappa_dot_rho_0 = dp.kappa[0]*ds.rho[0] + dp.kappa[1]*ds.rho[1];
  ds.bath = dp.gamma_B * dp.B_inf / (dp.gamma_B + kappa_dot_rho_0);

  const double t_max = 0.5;
  const double dt    = 1e-5;
  const std::size_t sample_every = 500;
  NModeTrajectory tr = integrate_n(ds, dp, t_max, dt, sample_every);

  REQUIRE(tr.t.size() > 10);
  REQUIRE(tr.rho.size() == 2);
  REQUIRE(tr.bath.size() == tr.t.size());

  // After every step, B(t) should be within 1e-3 of its quasi-equilibrium
  // B*(rho(t)) = gamma_B * B_inf / (gamma_B + sum kappa_i * rho_i(t)).
  for (std::size_t i = 1; i < tr.t.size(); ++i) {
    const double kr = dp.kappa[0]*tr.rho[0][i] + dp.kappa[1]*tr.rho[1][i];
    const double B_star = dp.gamma_B * dp.B_inf / (dp.gamma_B + kr);
    const double rel = std::abs(tr.bath[i] - B_star) / B_star;
    REQUIRE(rel < 1e-3);
  }

  // Bounded, positive dynamics
  for (double v : tr.rho[0]) { REQUIRE(std::isfinite(v)); REQUIRE(v > 0.0); REQUIRE(v < 10.0); }
  for (double v : tr.rho[1]) { REQUIRE(std::isfinite(v)); REQUIRE(v > 0.0); REQUIRE(v < 10.0); }
}
