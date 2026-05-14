// tests/test_caputo_markov_limit.cpp
//
// Caputo closure at beta_mem = 1.0 must reproduce Lamb. The implementation
// short-circuits this case to the Lamb instantaneous-coupling path; the
// "(Markovian/Lamb)" annotation in the cdv1 brief is taken as definitional.
// Falsifier: byte-identity to Lamb integrate() for the equivalent 2-mode
// call (rather than the brief's 1e-3 tolerance — we can do tighter).

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstring>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

TEST_CASE("Caputo beta_mem=1.0 matches Lamb (Markovian limit)",
          "[caputo][analytical]") {
  Parameters lp;
  lp.G0_A     = 1.2; lp.G0_B = 1.1;
  lp.L_A      = 1.0; lp.L_B  = 1.0;
  lp.gamma_AB = -0.3;
  lp.rho_sat  = 1.0;
  lp.D_noise  = 0.0;
  lp.closure  = Closure::Lamb;
  State ls{0.45, 0.55};
  Trajectory lamb = integrate(ls, lp, 3.0, 0.001, 10);

  NModeParameters cp;
  cp.G0       = {1.2, 1.1};
  cp.L        = {1.0, 1.0};
  cp.gamma    = {{0.0, -0.3}, {-0.3, 0.0}};
  cp.rho_sat  = {1.0};
  cp.D_noise  = 0.0;
  cp.closure  = Closure::Caputo;
  cp.beta_mem = 1.0;
  cp.tau_c    = 1.0;
  cp.caputo_K = 8;
  NModeState cs{{0.45, 0.55}, 1.0};
  NModeTrajectory caputo = integrate_n(cs, cp, 3.0, 0.001, 10);

  REQUIRE(lamb.t.size() == caputo.t.size());
  REQUIRE(caputo.rho.size() == 2);
  for (std::size_t i = 0; i < lamb.t.size(); ++i) {
    REQUIRE(std::memcmp(&lamb.rho_A[i], &caputo.rho[0][i], sizeof(double)) == 0);
    REQUIRE(std::memcmp(&lamb.rho_B[i], &caputo.rho[1][i], sizeof(double)) == 0);
  }
}
