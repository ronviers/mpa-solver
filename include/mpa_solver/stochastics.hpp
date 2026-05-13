// include/mpa_solver/stochastics.hpp  (internal)
#pragma once
#include <cmath>
#include <cstdint>
#include <random>

namespace mpa::solver::detail {

// Box-Muller transform on uniform draws. Returns a pair of independent N(0,1).
// We pull two uniforms from a single mt19937_64 instance per call; identical
// seed -> identical stream by construction.
struct BoxMuller {
  std::mt19937_64 rng;
  std::uniform_real_distribution<double> uni{0.0, 1.0};

  explicit BoxMuller(std::uint64_t seed) : rng(seed) {}

  // Returns one standard normal sample; caches the paired value.
  double next_normal() {
    if (has_cache_) {
      has_cache_ = false;
      return cached_;
    }
    double u1;
    do {
      u1 = uni(rng);
    } while (u1 <= 0.0);  // avoid log(0)
    const double u2 = uni(rng);
    const double r = std::sqrt(-2.0 * std::log(u1));
    const double theta = 2.0 * 3.14159265358979323846 * u2;
    cached_ = r * std::sin(theta);
    has_cache_ = true;
    return r * std::cos(theta);
  }

private:
  double cached_ = 0.0;
  bool has_cache_ = false;
};

}  // namespace mpa::solver::detail
