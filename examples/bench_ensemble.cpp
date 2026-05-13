// examples/bench_ensemble.cpp
// Quick wall-clock benchmark of a 1000-trajectory stochastic ensemble at the
// budget resolution from the handoff (dt=0.001, t_max=100).

#include <chrono>
#include <cstdio>

#include "mpa_solver/integrate.hpp"
#include "mpa_solver/version.hpp"

int main() {
  using namespace mpa::solver;
  Parameters p;
  // Competitive coupling (gamma>0) gives a bounded carrying capacity; the
  // trajectories don't run away even under noise, so the benchmark exercises
  // the full step budget rather than terminating early on non-finite.
  p.G0_A = 1.5; p.G0_B = 1.5;
  p.L_A  = 1.0; p.L_B  = 1.0;
  p.gamma_AB = 0.5;
  p.rho_sat  = 1.0e12;
  p.D_noise  = 0.001;
  p.seed     = 1;
  p.closure  = Closure::Lamb;

  State s0;
  s0.rho_A = 0.5; s0.rho_B = 0.5;

  std::printf("# mpa_solver %s\n", version_string());
  const auto t0 = std::chrono::steady_clock::now();
  auto trajs = ensemble(s0, p, /*t_max*/ 100.0, /*dt*/ 0.001, /*N*/ 1000, /*sample*/ 1);
  const auto t1 = std::chrono::steady_clock::now();
  const double s = std::chrono::duration<double>(t1 - t0).count();
  std::printf("ensemble 1000 trajectories, dt=0.001, t_max=100: %.3f s "
              "(%zu trajs, %zu samples/traj)\n",
              s, trajs.size(), trajs[0].t.size());
  return 0;
}
