// tests/test_reproducibility.cpp
//
// Bit-identical output for identical (params, seed). This is a load-bearing
// commitment: the auditor's `reproducibility_hash` fields per contract 02
// rely on the solver being deterministic.

#include <catch2/catch_test_macros.hpp>
#include <cstring>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

TEST_CASE("Stochastic reproducibility: same seed -> bit-identical", "[reproducibility][em]") {
  Parameters p;
  p.G0_A     = 1.1;
  p.G0_B     = 1.1;
  p.L_A      = 1.0;
  p.L_B      = 1.0;
  p.gamma_AB = -0.2;
  p.rho_sat  = 1.0;
  p.D_noise  = 0.01;
  p.seed     = 0xDEADBEEFCAFEBABEULL;
  p.closure  = Closure::Lamb;

  State s0;
  s0.rho_A = 0.4;
  s0.rho_B = 0.6;

  const double dt = 0.001;
  const double t_max = 10.0;

  Trajectory a = integrate(s0, p, t_max, dt, 1);
  Trajectory b = integrate(s0, p, t_max, dt, 1);

  REQUIRE(a.t.size() == b.t.size());
  REQUIRE(a.rho_A.size() == b.rho_A.size());
  REQUIRE(a.rho_B.size() == b.rho_B.size());
  for (std::size_t i = 0; i < a.t.size(); ++i) {
    // EXPECT bit-identity — std::memcmp of doubles is the tightest check.
    REQUIRE(std::memcmp(&a.t[i],     &b.t[i],     sizeof(double)) == 0);
    REQUIRE(std::memcmp(&a.rho_A[i], &b.rho_A[i], sizeof(double)) == 0);
    REQUIRE(std::memcmp(&a.rho_B[i], &b.rho_B[i], sizeof(double)) == 0);
  }
}

TEST_CASE("Deterministic reproducibility: D_noise=0 -> bit-identical regardless of seed",
          "[reproducibility][rk4]") {
  Parameters p;
  p.G0_A     = 1.2;
  p.G0_B     = 1.0;
  p.L_A      = 1.0;
  p.L_B      = 1.0;
  p.gamma_AB = -0.3;
  p.rho_sat  = 1.0;
  p.D_noise  = 0.0;
  p.closure  = Closure::Lamb;

  State s0;
  s0.rho_A = 0.5;
  s0.rho_B = 0.5;

  const double dt = 0.001;
  const double t_max = 5.0;

  p.seed = 1;
  Trajectory a = integrate(s0, p, t_max, dt, 1);
  p.seed = 999999;
  Trajectory b = integrate(s0, p, t_max, dt, 1);

  REQUIRE(a.t.size() == b.t.size());
  for (std::size_t i = 0; i < a.t.size(); ++i) {
    REQUIRE(std::memcmp(&a.rho_A[i], &b.rho_A[i], sizeof(double)) == 0);
    REQUIRE(std::memcmp(&a.rho_B[i], &b.rho_B[i], sizeof(double)) == 0);
  }
}
