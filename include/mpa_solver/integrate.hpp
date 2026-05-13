// include/mpa_solver/integrate.hpp
#pragma once
#include <cstddef>
#include <vector>
#include "types.hpp"

namespace mpa::solver {

// Integrate one trajectory. dt is the fixed integration step.
// Returns trajectory sampled every `sample_every` steps (default 1 = every step).
// For D_noise == 0: deterministic RK4. For D_noise > 0: Euler-Maruyama.
Trajectory integrate(State initial,
                     Parameters params,
                     double t_max,
                     double dt,
                     std::size_t sample_every = 1);

// Integrate N trajectories with seeds {seed, seed+1, ..., seed+N-1}.
// For deterministic runs (D_noise == 0), all trajectories are identical;
// caller should not request ensemble > 1 in that case.
std::vector<Trajectory> ensemble(State initial,
                                 Parameters params,
                                 double t_max,
                                 double dt,
                                 std::size_t N,
                                 std::size_t sample_every = 1);

}  // namespace mpa::solver
