// examples/bench_openmp.cpp
// Compare ensemble_n single-thread vs OpenMP timing. Demonstrates the
// MPA_SOLVER_OPENMP=ON wins on the ensemble loop. Each trajectory's RNG
// is seeded by (params.seed + trajectory_index), so bit-identity per seed
// is preserved regardless of thread schedule.

#include <chrono>
#include <cstdio>
#ifdef _OPENMP
#  include <omp.h>
#endif

#include "mpa_solver/integrate.hpp"
#include "mpa_solver/version.hpp"

int main() {
  using namespace mpa::solver;
  NModeParameters p;
  p.G0       = {1.5, 1.5};
  p.L        = {1.0, 1.0};
  p.gamma    = {{0.0, 0.5}, {0.5, 0.0}};
  p.rho_sat  = {1.0e12};
  p.D_noise  = 0.001;
  p.seed     = 1;
  p.closure  = Closure::Lamb;
  NModeState s{{0.05, 0.05}, 1.0};

  const double dt = 0.001;
  const double t_max = 100.0;
  const std::size_t N = 1000;

  std::printf("# mpa_solver %s\n", version_string());
#ifdef _OPENMP
  std::printf("# OpenMP enabled, omp_get_max_threads = %d\n", omp_get_max_threads());
#else
  std::printf("# OpenMP disabled at build time\n");
#endif

  const auto t0 = std::chrono::steady_clock::now();
  auto trajs = ensemble_n(s, p, t_max, dt, N, 1);
  const auto t1 = std::chrono::steady_clock::now();
  const double secs = std::chrono::duration<double>(t1 - t0).count();
  std::printf("ensemble_n 1000 trajectories, dt=0.001, t_max=100: %.3f s "
              "(%zu trajs, %zu samples/traj)\n",
              secs, trajs.size(), trajs[0].t.size());
  return 0;
}
