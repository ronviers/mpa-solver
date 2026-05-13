// tests/test_ensemble_smoke.cpp
//
// Ensemble of stochastic trajectories near s_critical (G0 approx L).
// Verifies:
//   - All trajectories are finite.
//   - Per-sample variance grows initially then saturates (NESS).
//   - No NaN/Inf appears anywhere.

#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <cmath>
#include <vector>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

TEST_CASE("Ensemble smoke: 200 trajectories near s_critical", "[ensemble][em]") {
  Parameters p;
  p.G0_A     = 1.0;     // s_critical: G0 == L
  p.G0_B     = 1.0;
  p.L_A      = 1.0;
  p.L_B      = 1.0;
  p.gamma_AB = -0.1;
  p.rho_sat  = 1.0;
  p.D_noise  = 0.005;
  p.seed     = 42;
  p.closure  = Closure::Lamb;

  State s0;
  s0.rho_A = 0.5;
  s0.rho_B = 0.5;

  const double dt = 0.001;
  const double t_max = 20.0;
  const std::size_t N = 200;
  const std::size_t sample_every = 50;  // keep memory modest

  auto trajs = ensemble(s0, p, t_max, dt, N, sample_every);
  REQUIRE(trajs.size() == N);

  const std::size_t S = trajs[0].t.size();
  REQUIRE(S > 100);
  for (const auto& tr : trajs) {
    REQUIRE(tr.t.size() == S);
    for (double v : tr.rho_A) REQUIRE(std::isfinite(v));
    for (double v : tr.rho_B) REQUIRE(std::isfinite(v));
  }

  // Variance vs time for rho_A.
  std::vector<double> var_A(S, 0.0);
  for (std::size_t i = 0; i < S; ++i) {
    double mean = 0.0;
    for (std::size_t k = 0; k < N; ++k) mean += trajs[k].rho_A[i];
    mean /= static_cast<double>(N);
    double sq = 0.0;
    for (std::size_t k = 0; k < N; ++k) {
      const double d = trajs[k].rho_A[i] - mean;
      sq += d * d;
    }
    var_A[i] = sq / static_cast<double>(N);
    REQUIRE(std::isfinite(var_A[i]));
  }

  // var(t=0) is ~0 (all trajectories start at same point). Variance must grow.
  REQUIRE(var_A.front() < 1e-15);
  // Late-time variance should be appreciably above early-time variance.
  const double early = var_A[std::min<std::size_t>(S / 10, S - 1)];
  const double late  = var_A[S - 1];
  REQUIRE(late > early);
  // Saturation: the last quarter's mean variance is within an OOM of the
  // third-quarter mean (variance has stopped growing roughly linearly).
  auto mean_window = [&](std::size_t lo, std::size_t hi) {
    double s = 0.0;
    for (std::size_t i = lo; i < hi; ++i) s += var_A[i];
    return s / static_cast<double>(hi - lo);
  };
  const double mid_q  = mean_window(S / 2,     3 * S / 4);
  const double last_q = mean_window(3 * S / 4, S);
  REQUIRE(last_q < 10.0 * mid_q);
  REQUIRE(last_q > 0.1  * mid_q);
}
