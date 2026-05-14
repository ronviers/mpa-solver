// tests/test_milstein_em_agreement.cpp
//
// For additive noise (the only v2 stochastic path), the Milstein correction
// term (1/2) * b * b' * dt * (xi^2 - 1) is identically zero because b' = 0.
// Milstein and Euler-Maruyama must therefore produce byte-identical output.
// The scheme selector is wired in now so v3 multiplicative-noise work has
// the API in place.

#include <catch2/catch_test_macros.hpp>
#include <cstring>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

TEST_CASE("Milstein == Euler-Maruyama on additive-noise paths (v2)",
          "[milstein][reproducibility]") {
  NModeParameters p;
  p.G0       = {1.2, 1.1};
  p.L        = {1.0, 1.0};
  p.gamma    = {{0.0, -0.3}, {-0.3, 0.0}};
  p.rho_sat  = {1.0};
  p.D_noise  = 0.01;
  p.seed     = 9999;
  p.closure  = Closure::Lamb;
  NModeState s{{0.45, 0.55}, 1.0};

  const double dt = 0.001;
  const double t_max = 3.0;

  p.sde_scheme = SDEScheme::EulerMaruyama;
  NModeTrajectory em = integrate_n(s, p, t_max, dt, 1);
  p.sde_scheme = SDEScheme::Milstein;
  NModeTrajectory mi = integrate_n(s, p, t_max, dt, 1);

  REQUIRE(em.t.size() == mi.t.size());
  REQUIRE(em.rho.size() == mi.rho.size());
  for (std::size_t i = 0; i < em.t.size(); ++i) {
    REQUIRE(std::memcmp(&em.rho[0][i], &mi.rho[0][i], sizeof(double)) == 0);
    REQUIRE(std::memcmp(&em.rho[1][i], &mi.rho[1][i], sizeof(double)) == 0);
  }
}
