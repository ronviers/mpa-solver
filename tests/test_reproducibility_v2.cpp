// tests/test_reproducibility_v2.cpp
//
// v2 extension of the v0 reproducibility test. Bit-identity across runs for
// each new closure path (Lamb N-mode, DynamicBath, Caputo with beta != 1).

#include <catch2/catch_test_macros.hpp>
#include <cstring>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

namespace {

void require_traj_byte_eq(const NModeTrajectory& a, const NModeTrajectory& b) {
  REQUIRE(a.t.size() == b.t.size());
  REQUIRE(a.rho.size() == b.rho.size());
  for (std::size_t i = 0; i < a.t.size(); ++i) {
    REQUIRE(std::memcmp(&a.t[i], &b.t[i], sizeof(double)) == 0);
  }
  for (std::size_t m = 0; m < a.rho.size(); ++m) {
    REQUIRE(a.rho[m].size() == b.rho[m].size());
    for (std::size_t i = 0; i < a.rho[m].size(); ++i) {
      REQUIRE(std::memcmp(&a.rho[m][i], &b.rho[m][i], sizeof(double)) == 0);
    }
  }
}

}  // namespace

TEST_CASE("Reproducibility: N-mode Lamb", "[reproducibility][v2]") {
  NModeParameters p;
  p.G0       = {1.2, 1.1};
  p.L        = {1.0, 1.0};
  p.gamma    = {{0.0, -0.3}, {-0.3, 0.0}};
  p.rho_sat  = {1.0};
  p.D_noise  = 0.01;
  p.seed     = 0x1234567890ABCDEFULL;
  p.closure  = Closure::Lamb;
  NModeState s{{0.4, 0.6}, 1.0};
  NModeTrajectory a = integrate_n(s, p, 2.0, 0.001, 5);
  NModeTrajectory b = integrate_n(s, p, 2.0, 0.001, 5);
  require_traj_byte_eq(a, b);
}

TEST_CASE("Reproducibility: DynamicBath", "[reproducibility][v2]") {
  NModeParameters p;
  p.G0       = {1.2, 1.1};
  p.L        = {1.0, 1.0};
  p.gamma    = {{0.0, -0.3}, {-0.3, 0.0}};
  p.rho_sat  = {1.0};
  p.D_noise  = 0.005;
  p.seed     = 0xC0FFEE1234567890ULL;
  p.closure  = Closure::DynamicBath;
  p.gamma_B  = 10.0;
  p.B_inf    = 1.0;
  p.kappa    = {0.1, 0.1};
  NModeState s{{0.4, 0.6}, 1.0};
  NModeTrajectory a = integrate_n(s, p, 1.0, 0.0005, 2);
  NModeTrajectory b = integrate_n(s, p, 1.0, 0.0005, 2);
  require_traj_byte_eq(a, b);
}

TEST_CASE("Reproducibility: Caputo (beta < 1, SoE path)",
          "[reproducibility][v2]") {
  NModeParameters p;
  p.G0       = {1.2, 1.1};
  p.L        = {1.0, 1.0};
  p.gamma    = {{0.0, -0.3}, {-0.3, 0.0}};
  p.rho_sat  = {1.0};
  p.D_noise  = 0.005;
  p.seed     = 0xBADD00DDF00DULL;
  p.closure  = Closure::Caputo;
  p.beta_mem = 0.6;
  p.tau_c    = 1.0;
  p.caputo_K = 6;
  NModeState s{{0.4, 0.6}, 1.0};
  NModeTrajectory a = integrate_n(s, p, 1.0, 0.001, 5);
  NModeTrajectory b = integrate_n(s, p, 1.0, 0.001, 5);
  require_traj_byte_eq(a, b);
}
