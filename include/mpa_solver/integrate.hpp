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

// ----- v2 N-mode API -----

// Integrate one N-mode trajectory under the configured closure and scheme.
// For N == 2 with reciprocal symmetric coupling, output is byte-identical
// to the v0 2-mode `integrate()` path.
NModeTrajectory integrate_n(NModeState initial,
                            NModeParameters params,
                            double t_max,
                            double dt,
                            std::size_t sample_every = 1);

// Ensemble over seeds {seed, seed+1, ..., seed+N_trajectories-1}.
// Optionally parallelized via OpenMP (gated on -DMPA_SOLVER_OPENMP=ON).
// Bit-identity per seed is preserved regardless of thread schedule because
// each trajectory's RNG is seeded only by (params.seed + index).
std::vector<NModeTrajectory> ensemble_n(NModeState initial,
                                        NModeParameters params,
                                        double t_max,
                                        double dt,
                                        std::size_t N_trajectories,
                                        std::size_t sample_every = 1);

}  // namespace mpa::solver
