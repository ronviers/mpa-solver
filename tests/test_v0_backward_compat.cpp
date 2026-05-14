// tests/test_v0_backward_compat.cpp
//
// Bit-identity gate against the captured v0 reference trajectory
// (tests/fixtures/v0_reference_traj.json). Every double in the v2 output of
// the 2-mode Lamb path must equal the v0 reference, bit-for-bit, parsed via
// memcmp on the hex-encoded bit patterns. Any future change that breaks this
// requires a patch bump and a fresh fixture (documented in the commit).

#include <catch2/catch_test_macros.hpp>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "mpa_solver/integrate.hpp"

using namespace mpa::solver;

namespace {

// Minimal JSON extractor for the bit-arrays we wrote. The fixture format is
// stable and hand-written; a real JSON parser is overkill for the test.
std::vector<std::uint64_t> parse_hex_array(const std::string& json,
                                           const std::string& key) {
  std::vector<std::uint64_t> out;
  const std::string token = "\"" + key + "\"";
  const auto pos = json.find(token);
  if (pos == std::string::npos) return out;
  const auto lb = json.find('[', pos);
  const auto rb = json.find(']', lb);
  if (lb == std::string::npos || rb == std::string::npos) return out;
  std::string slice = json.substr(lb + 1, rb - lb - 1);
  for (char& c : slice) if (c == ',' || c == '"') c = ' ';
  std::istringstream iss(slice);
  std::string tok;
  while (iss >> tok) {
    if (tok.size() >= 2 && tok[0] == '0' && tok[1] == 'x') {
      out.push_back(std::stoull(tok, nullptr, 16));
    }
  }
  return out;
}

double bits_to_double(std::uint64_t u) {
  double d;
  std::memcpy(&d, &u, sizeof(d));
  return d;
}

}  // namespace

TEST_CASE("v0 backward-compat: 2-mode Lamb path is bit-identical to fixture",
          "[v0_compat][reproducibility]") {
  // Locate the fixture relative to the source tree.
  std::ifstream f(std::string(MPA_SOLVER_SOURCE_DIR) + "/tests/fixtures/v0_reference_traj.json");
  REQUIRE(f.is_open());
  std::stringstream buf; buf << f.rdbuf();
  const std::string json = buf.str();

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

  const double dt = 0.001;
  const double t_max = 5.0;
  const std::size_t sample_every = 25;

  Trajectory tr = integrate(s0, p, t_max, dt, sample_every);

  const auto t_bits     = parse_hex_array(json, "t_bits");
  const auto rho_A_bits = parse_hex_array(json, "rho_A_bits");
  const auto rho_B_bits = parse_hex_array(json, "rho_B_bits");

  REQUIRE(t_bits.size() == tr.t.size());
  REQUIRE(rho_A_bits.size() == tr.rho_A.size());
  REQUIRE(rho_B_bits.size() == tr.rho_B.size());

  for (std::size_t i = 0; i < tr.t.size(); ++i) {
    const double exp_t = bits_to_double(t_bits[i]);
    const double exp_A = bits_to_double(rho_A_bits[i]);
    const double exp_B = bits_to_double(rho_B_bits[i]);
    REQUIRE(std::memcmp(&tr.t[i],     &exp_t, sizeof(double)) == 0);
    REQUIRE(std::memcmp(&tr.rho_A[i], &exp_A, sizeof(double)) == 0);
    REQUIRE(std::memcmp(&tr.rho_B[i], &exp_B, sizeof(double)) == 0);
  }
}
