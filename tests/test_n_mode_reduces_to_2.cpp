// tests/test_n_mode_reduces_to_2.cpp
//
// integrate_n with N=2 + Lamb + reciprocal-symmetric + scalar rho_sat must
// produce byte-identical output to the v0 integrate() path. The internal
// dispatch (can_dispatch_v0 in integrate_nmode.cpp) makes this guarantee.

#include <catch2/catch_test_macros.hpp>
#include <cstring>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

TEST_CASE("integrate_n N=2 reduces byte-identically to v0 integrate",
          "[n_mode][reproducibility]") {
  // v0 call
  Parameters vp;
  vp.G0_A     = 1.2;
  vp.G0_B     = 1.1;
  vp.L_A      = 1.0;
  vp.L_B      = 1.0;
  vp.gamma_AB = -0.3;
  vp.rho_sat  = 1.0;
  vp.D_noise  = 0.01;
  vp.seed     = 0xDEADC0DE12345ULL;
  vp.closure  = Closure::Lamb;
  State vs;
  vs.rho_A = 0.4;
  vs.rho_B = 0.6;

  // N-mode call structured identically
  NModeParameters np;
  np.G0       = {1.2, 1.1};
  np.L        = {1.0, 1.0};
  np.gamma    = {{0.0, -0.3}, {-0.3, 0.0}};
  np.rho_sat  = {1.0};
  np.D_noise  = 0.01;
  np.seed     = vp.seed;
  np.closure  = Closure::Lamb;
  NModeState ns;
  ns.rho = {0.4, 0.6};

  const double dt = 0.001;
  const double t_max = 3.0;
  const std::size_t sample_every = 10;

  Trajectory       a = integrate(vs, vp, t_max, dt, sample_every);
  NModeTrajectory  b = integrate_n(ns, np, t_max, dt, sample_every);

  REQUIRE(b.rho.size() == 2);
  REQUIRE(a.t.size() == b.t.size());
  REQUIRE(a.rho_A.size() == b.rho[0].size());
  REQUIRE(a.rho_B.size() == b.rho[1].size());

  for (std::size_t i = 0; i < a.t.size(); ++i) {
    REQUIRE(std::memcmp(&a.t[i],     &b.t[i],     sizeof(double)) == 0);
    REQUIRE(std::memcmp(&a.rho_A[i], &b.rho[0][i], sizeof(double)) == 0);
    REQUIRE(std::memcmp(&a.rho_B[i], &b.rho[1][i], sizeof(double)) == 0);
  }
}
