// examples/chit_sweep.cpp
//
// Native sanity example: integrate at a single operating point and write the
// trajectory to stdout as CSV. Intended for benchmark/inspection, not for
// downstream consumers (the auditor consumes the WASM module directly).
//
// Usage:
//   ./chit_sweep > traj.csv
// or with a few overrides:
//   ./chit_sweep --G0 1.2 --gamma -0.3 --t_max 50 --dt 0.001

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

#include "mpa_solver/integrate.hpp"
#include "mpa_solver/version.hpp"

using namespace mpa::solver;

namespace {
double arg_double(int argc, char** argv, const char* name, double fallback) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (std::strcmp(argv[i], name) == 0) return std::atof(argv[i + 1]);
  }
  return fallback;
}
}  // namespace

int main(int argc, char** argv) {
  Parameters p;
  p.G0_A     = arg_double(argc, argv, "--G0",      1.2);
  p.G0_B     = p.G0_A;
  p.L_A      = arg_double(argc, argv, "--L",       1.0);
  p.L_B      = p.L_A;
  p.gamma_AB = arg_double(argc, argv, "--gamma",  -0.3);
  p.rho_sat  = arg_double(argc, argv, "--rho_sat", 1.0);
  p.D_noise  = arg_double(argc, argv, "--D",       0.0);
  p.seed     = 0;
  p.closure  = Closure::Lamb;

  const double t_max = arg_double(argc, argv, "--t_max", 50.0);
  const double dt    = arg_double(argc, argv, "--dt",    0.001);

  State s0;
  s0.rho_A = arg_double(argc, argv, "--rho_A0", 0.5);
  s0.rho_B = arg_double(argc, argv, "--rho_B0", 0.5);

  std::fprintf(stderr, "# mpa_solver %s\n", version_string());
  std::fprintf(stderr,
               "# G0=%g L=%g gamma=%g rho_sat=%g D=%g t_max=%g dt=%g\n",
               p.G0_A, p.L_A, p.gamma_AB, p.rho_sat, p.D_noise, t_max, dt);

  const auto t0 = std::chrono::steady_clock::now();
  Trajectory traj = integrate(s0, p, t_max, dt, 1);
  const auto t1 = std::chrono::steady_clock::now();
  const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
  std::fprintf(stderr,
               "# integrated %zu samples in %.3f ms\n", traj.t.size(), ms);

  std::printf("t,rho_A,rho_B\n");
  for (std::size_t i = 0; i < traj.t.size(); ++i) {
    std::printf("%.6f,%.9g,%.9g\n", traj.t[i], traj.rho_A[i], traj.rho_B[i]);
  }
  return 0;
}
