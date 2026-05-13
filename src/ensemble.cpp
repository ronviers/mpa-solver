// src/ensemble.cpp
//
// Ensemble integration: loop over N seeds {seed, seed+1, ..., seed+N-1}.
// Caller is responsible for not requesting N > 1 with D_noise == 0
// (the library will still produce N identical trajectories in that case).

#include <cstddef>
#include <vector>

#include "mpa_solver/integrate.hpp"

namespace mpa::solver {

std::vector<Trajectory> ensemble(State initial,
                                 Parameters params,
                                 double t_max,
                                 double dt,
                                 std::size_t N,
                                 std::size_t sample_every) {
  std::vector<Trajectory> out;
  out.reserve(N);
  const std::uint64_t base_seed = params.seed;
  for (std::size_t i = 0; i < N; ++i) {
    params.seed = base_seed + static_cast<std::uint64_t>(i);
    out.push_back(integrate(initial, params, t_max, dt, sample_every));
  }
  return out;
}

}  // namespace mpa::solver
