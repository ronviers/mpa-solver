// tests/fixtures/dump_v0_reference.cpp
//
// One-shot generator for tests/fixtures/v0_reference_traj.json.
// Runs a representative 2-mode integration with the v0 code path and writes
// the full trajectory to JSON. This fixture is the byte-identity gate for
// every future change touching the 2-mode kernel.
//
// The chosen point exercises both the gain-saturation term and the bilinear
// coupling, with finite stochastic forcing so EM noise reproducibility is
// also exercised.

#include <cstdio>
#include <cstdint>
#include <cstring>
#include <string>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

int main() {
  Parameters p;
  p.G0_A     = 1.2;
  p.G0_B     = 1.1;
  p.L_A      = 1.0;
  p.L_B      = 1.0;
  p.gamma_AB = -0.3;
  p.rho_sat  = 1.0;
  p.D_noise  = 0.01;
  p.seed     = 0xC0FFEE0DDF00D123ULL;
  p.closure  = Closure::Lamb;

  State s0;
  s0.rho_A = 0.45;
  s0.rho_B = 0.55;

  const double dt    = 0.001;
  const double t_max = 5.0;
  const std::size_t sample_every = 25;

  Trajectory tr = integrate(s0, p, t_max, dt, sample_every);

  std::printf("{\n");
  std::printf("  \"spec\": {\n");
  std::printf("    \"G0_A\": %.17g, \"G0_B\": %.17g,\n", p.G0_A, p.G0_B);
  std::printf("    \"L_A\": %.17g, \"L_B\": %.17g,\n", p.L_A, p.L_B);
  std::printf("    \"gamma_AB\": %.17g, \"rho_sat\": %.17g,\n", p.gamma_AB, p.rho_sat);
  std::printf("    \"D_noise\": %.17g, \"seed\": %llu,\n",
              p.D_noise, static_cast<unsigned long long>(p.seed));
  std::printf("    \"closure\": \"Lamb\",\n");
  std::printf("    \"rho_A0\": %.17g, \"rho_B0\": %.17g,\n", s0.rho_A, s0.rho_B);
  std::printf("    \"dt\": %.17g, \"t_max\": %.17g, \"sample_every\": %zu\n",
              dt, t_max, sample_every);
  std::printf("  },\n");
  std::printf("  \"n_samples\": %zu,\n", tr.t.size());
  // We dump bit-exact hex of each double so the test compares bit-for-bit.
  auto bits = [](double d) -> std::uint64_t {
    std::uint64_t u; std::memcpy(&u, &d, sizeof(u)); return u;
  };
  auto emit = [&](const char* name, const std::vector<double>& v) {
    std::printf("  \"%s_bits\": [", name);
    for (std::size_t i = 0; i < v.size(); ++i) {
      std::printf("%s\"0x%016llx\"", i ? "," : "",
                  static_cast<unsigned long long>(bits(v[i])));
    }
    std::printf("]");
  };
  emit("t", tr.t);
  std::printf(",\n");
  emit("rho_A", tr.rho_A);
  std::printf(",\n");
  emit("rho_B", tr.rho_B);
  std::printf("\n}\n");
  return 0;
}
